function mdl = build_GFM_microgrid(P, eq, opts)
%BUILD_GFM_MICROGRID  Generate the averaged EMT model of the microgrid in Simulink.
%
%   mdl = build_GFM_microgrid(P, eq)
%   mdl = build_GFM_microgrid(P, eq, opts)
%
%   Builds GFM_microgrid.slx from the parameters P - no number is typed by
%   hand - with Simscape Electrical (Specialized Power Systems) blocks:
%     per inverter  three controlled voltage sources (averaged inverter),
%                   V-I measurement, series RL filter, shunt capacitor,
%                   V-I measurement, a control subsystem that runs
%                   vsm_control.m (the SAME code as the MATLAB model),
%                   a transport delay Td, and a constant [J; D] input
%                   (later replaced by the screening module / attacks)
%     network       RL lines; each load as R in parallel with Rs + jX,
%                   exactly as in the MATLAB model
%   Controller states start at the equilibrium eq; the circuit starts at 0.
%   Logged per inverter i: meas<i> = [omega, P, Q, |v_c|, theta] (timeseries).
%   Four scopes: Scope_Frequency_Hz, Scope_P_pu, Scope_Q_pu, Scope_Vc_pu
%   (each shows every inverter).
%   Tidy layout: each inverter becomes one block INV<i> (inputs [J; D],
%   output meas, three-phase terminal) and each load one block LOAD<b>.
%
%   opts (all optional)
%     .name         model name                         'GFM_microgrid'
%     .folder       where to save the .slx              this file's folder
%     .Tsim         stop time [s]                       5
%     .maxStep      solver max step [s]                 2e-5
%     .relTol       solver relative tolerance           1e-4
%     .cvsPlusPort  which physical port (1 or 2) of the Controlled Voltage
%                   Source is '+'                       2
%                   (check_against_simulink tries both automatically)
%     .save         save the .slx                       true
%     .open         open the model when done            false
%     .scopes       add the four scopes                 true
%     .tidy         group each inverter and load into
%                   one block, then auto-arrange        true
%     .JD           {} = constant [J0; D; 0]; or a cell with one matrix
%                   [t, J, D] or [t, J, D, dPref] per inverter (attack,
%                   module output, dispatch step; held between samples) {}
%     .discrete     true: powergui Discrete (Tustin) and fixed-step ode4
%                   at .Ts, the usual EMT set-up for converters (fast and
%                   robust); false: continuous ode23tb   true
%     .Ts           sample time in discrete mode [s]    1e-5
%     .logDecimation  log every n-th step (discrete)    10
%     .switching    false: averaged inverter (controlled voltage sources);
%                   true: SWITCHING-LEVEL two-level IGBT bridge (Universal
%                   Bridge, IGBT/diodes) fed from a split DC link Vdc with
%                   the midpoint grounded, sine-triangle PWM at f_sw
%                   (carrier valley at t = 0), measurements sampled at the
%                   carrier peaks and valleys (2 f_sw, the usual DSP
%                   double-update sampling, which removes the ripple from
%                   the controller inputs) and the transport delay reduced
%                   by the mean sampling delay 1/(4 f_sw), so that the total
%                   delay equals Td of the model. Needs .Ts <= 1e-6.  false
%     .Vdc          DC-link voltage in switching mode [V]      800
%     .fsw          carrier frequency [Hz]              P.inv(i).fsw
%     .logWaveforms log abc waveforms of inverter 1: wf1 = [v_c(abc) V,
%                   i_f(abc) A, i_o(abc) A] every .wfDecimation steps  false
%     .wfDecimation                                     5
%     .loadStep     [] or struct('bus', b, 'dP', pu, 't', s): a resistive
%                   load of dP (at 1 pu voltage) switched on at bus b at
%                   time t through a three-phase breaker           []
%
%   Needs Simulink, Simscape Electrical, and the project folders on the
%   path (the model calls vsm_control.m).

if nargin < 3
    opts = struct();
end
def = struct('name', 'GFM_microgrid', 'folder', fileparts(mfilename('fullpath')), ...
             'Tsim', 5, 'maxStep', 2e-5, 'relTol', 1e-4, 'cvsPlusPort', 2, ...
             'save', true, 'open', false, 'scopes', true, 'tidy', true, ...
             'discrete', true, 'Ts', 1e-5, 'logDecimation', 10, ...
             'switching', false, 'Vdc', 800, 'fsw', [], 'logWaveforms', false, ...
             'wfDecimation', 5);
def.loadStep = [];
def.JD = {};
fn = fieldnames(def);
for k = 1:numel(fn)
    if ~isfield(opts, fn{k})
        opts.(fn{k}) = def.(fn{k});
    end
end

mdl = opts.name;
if bdIsLoaded(mdl)
    close_system(mdl, 0);
end
ws = warning('off', 'all');    % an older saved GFM_microgrid.slx on the path is harmless here
new_system(mdl);
warning(ws);
if opts.discrete
    % The continuous set-up (variable-step ode23tb) crawled with steps of
    % ~1e-11 s on this model (R2024b); a discretised circuit with a
    % fixed-step solver is the standard EMT practice for converters.
    set_param(mdl, 'SolverType', 'Fixed-step', 'Solver', 'ode4', 'FixedStep', num2s(opts.Ts), ...
              'StopTime', num2s(opts.Tsim), 'ReturnWorkspaceOutputs', 'on');
else
    set_param(mdl, 'Solver', 'ode23tb', 'StopTime', num2s(opts.Tsim), ...
              'MaxStep', num2s(opts.maxStep), 'RelTol', num2s(opts.relTol), ...
              'ReturnWorkspaceOutputs', 'on');     % sim() returns the logged signals
end

b   = P.base;
lay = network_layout(P);

% ---- Library blocks (found by name, so library reorganisations do not matter) ----
L.gui    = lib_block('powergui');
L.branch = lib_block('branch');
L.vi     = lib_block('vimeas');
L.cvs    = lib_block('cvs');
L.gnd    = lib_block('ground');
if opts.switching
    if ~opts.discrete || opts.Ts > 2e-6
        error('GFM:emtBuild', 'Switching model: use discrete mode with Ts <= 2e-6 (got %g).', opts.Ts);
    end
    L.bridge = lib_block('bridge');
    L.dcsrc  = lib_block('dcsrc');
    opts.tidy = false;               % the grouping list below is for the averaged model
end

add_block(L.gui, [mdl '/powergui'], 'Position', [20 20 110 60]);
if opts.discrete
    set_params([mdl '/powergui'], 'SimulationMode', 'Discrete', 'SampleTime', num2s(opts.Ts));
else
    set_params([mdl '/powergui'], 'SimulationMode', 'Continuous');
end

busTerm = cell(1, P.net.nBus);      % physical port handles (1x3) of each bus

% ---- Inverters ----
for i = 1:P.nInv
    pI = P.inv(i);
    y0 = 100 + (i - 1) * 320;
    nm = sprintf('INV%d', i);

    % Control subsystem, J/D input, delay, demux, logging
    ctrl = [mdl '/' nm '_control'];
    build_controller(ctrl, P, eq, lay, i, [140 y0 290 y0+160]);
    if isempty(opts.JD)
        add_block('simulink/Sources/Constant', [mdl '/' nm '_JD'], ...
                  'Value', mat2str([pI.J0; pI.D; 0], 12), 'Position', [20 y0+120 90 y0+150]);
    else                                   % trajectory [t, J, D] or [t, J, D, dPref] (attacks, module output)
        vn = sprintf('JD%d', i);
        add_block('simulink/Sources/From Workspace', [mdl '/' nm '_JD'], 'VariableName', vn, ...
                  'Interpolate', 'off', 'OutputAfterFinalValue', 'Holding final value', ...
                  'Position', [20 y0+120 90 y0+150]);
        assignin(get_param(mdl, 'ModelWorkspace'), vn, opts.JD{i});
    end
    fsw = pI.fsw;
    if ~isempty(opts.fsw)
        fsw = opts.fsw;
    end
    Tdel = pI.Td;
    if opts.switching
        Tdel = pI.Td - 1 / (4 * fsw);   % sampling at 2 fsw adds 1/(4 fsw) on average
    end
    add_block('simulink/Continuous/Transport Delay', [mdl '/' nm '_delay'], ...
              'DelayTime', num2s(Tdel), 'Position', [330 y0+20 390 y0+50]);
    add_block('simulink/Signal Routing/Demux', [mdl '/' nm '_demux'], ...
              'Outputs', '3', 'Position', [420 y0 430 y0+90]);
    add_block('simulink/Sinks/To Workspace', [mdl '/' nm '_log'], ...
              'VariableName', sprintf('meas%d', i), 'SaveFormat', 'Timeseries', ...
              'Position', [330 y0+180 420 y0+210]);
    if opts.discrete
        set_param([mdl '/' nm '_log'], 'Decimation', num2str(opts.logDecimation));
    end
    add_line(mdl, [nm '_JD/1'],      [nm '_control/4'], 'autorouting', 'on');
    add_line(mdl, [nm '_control/1'], [nm '_delay/1'],   'autorouting', 'on');
    add_line(mdl, [nm '_delay/1'],   [nm '_demux/1'],   'autorouting', 'on');
    add_line(mdl, [nm '_control/2'], [nm '_log/1'],     'autorouting', 'on');

    gC = [mdl '/' nm '_gnd_src'];
    add_block(L.gnd, gC, 'Position', [480 y0+230 510 y0+260]);
    vi1 = [mdl '/' nm '_VI_filter'];
    add_block(L.vi, vi1, 'Position', [600 y0 650 y0+150]);
    set_params(vi1, 'VoltageMeasurement', 'phase-to-ground', 'CurrentMeasurement', 'yes');
    if ~opts.switching
        % Averaged inverter: one controlled voltage source per phase
        phaseNames = 'abc';
        for ph = 1:3
            src = sprintf('%s/%s_src%c', mdl, nm, phaseNames(ph));
            add_block(L.cvs, src, 'Position', [470 y0+(ph-1)*70 510 y0+(ph-1)*70+40]);
            add_line(mdl, sprintf('%s_demux/%d', nm, ph), [get_param(src, 'Name') '/1'], ...
                     'autorouting', 'on');
            [plus, minus] = cvs_terminals(src, opts.cvsPlusPort);
            pconnect(mdl, plus, port_of(vi1, 'LConn', ph));
            pconnect(mdl, minus, port_of(gC, 'LConn', 1));
        end
    else
        build_switching_stage(mdl, nm, L, y0, opts.Vdc, fsw, gC, vi1);
    end

    % LC filter
    lf = [mdl '/' nm '_Lf'];
    add_block(L.branch, lf, 'Position', [710 y0+30 760 y0+120]);
    set_params(lf, 'BranchType', 'RL', 'Resistance', num2s(pI.Rf * b.Zb), ...
               'Inductance', num2s(pI.Lf * b.Lb));
    cf = [mdl '/' nm '_Cf'];
    add_block(L.branch, cf, 'Position', [800 y0+170 850 y0+260]);
    set_params(cf, 'BranchType', 'C', 'Capacitance', num2s(pI.Cf * b.Cb));
    gF = [mdl '/' nm '_gnd_Cf'];
    add_block(L.gnd, gF, 'Position', [880 y0+280 910 y0+310]);
    vi2 = [mdl '/' nm '_VI_out'];
    add_block(L.vi, vi2, 'Position', [920 y0 970 y0+150]);
    set_params(vi2, 'VoltageMeasurement', 'phase-to-ground', 'CurrentMeasurement', 'yes');
    for ph = 1:3
        pconnect(mdl, port_of(vi1, 'RConn', ph), port_of(lf, 'LConn', ph));
        pconnect(mdl, port_of(lf, 'RConn', ph),  port_of(vi2, 'LConn', ph));
        pconnect(mdl, port_of(lf, 'RConn', ph),  port_of(cf, 'LConn', ph));
        pconnect(mdl, port_of(cf, 'RConn', ph),  port_of(gF, 'LConn', 1));
    end

    % Measurements into the controller: v_c, i_f, i_o
    mSrc = {[nm '_VI_out/1'], [nm '_VI_filter/2'], [nm '_VI_out/2']};
    for k = 1:3
        if opts.switching          % DSP sampling at the carrier peaks and valleys
            zh = sprintf('%s_ZOH%d', nm, k);
            add_block('simulink/Discrete/Zero-Order Hold', [mdl '/' zh], ...
                      'SampleTime', num2s(1 / (2 * fsw)), 'Position', [1000 y0+40*k 1030 y0+40*k+25]);
            add_line(mdl, mSrc{k}, [zh '/1'], 'autorouting', 'on');
            add_line(mdl, [zh '/1'], sprintf('%s_control/%d', nm, k), 'autorouting', 'on');
        else
            add_line(mdl, mSrc{k}, sprintf('%s_control/%d', nm, k), 'autorouting', 'on');
        end
    end
    if opts.logWaveforms && i == 1
        add_block('simulink/Signal Routing/Mux', [mdl '/' nm '_wfmux'], 'Inputs', '3', ...
                  'Position', [1060 y0+200 1070 y0+260]);
        add_line(mdl, [nm '_VI_out/1'],    [nm '_wfmux/1'], 'autorouting', 'on');
        add_line(mdl, [nm '_VI_filter/2'], [nm '_wfmux/2'], 'autorouting', 'on');
        add_line(mdl, [nm '_VI_out/2'],    [nm '_wfmux/3'], 'autorouting', 'on');
        add_block('simulink/Sinks/To Workspace', [mdl '/' nm '_wflog'], ...
                  'VariableName', sprintf('wf%d', i), 'SaveFormat', 'Timeseries', ...
                  'Decimation', num2str(opts.wfDecimation), 'Position', [1100 y0+215 1180 y0+245]);
        add_line(mdl, [nm '_wfmux/1'], [nm '_wflog/1'], 'autorouting', 'on');
    end

    busTerm{P.net.invBus(i)} = all_ports(vi2, 'RConn');
end

% ---- Loads and virtual resistors (branches to ground) ----
loadBus = [];
if ~isempty(P.loads)
    loadBus = [P.loads.bus];
end
for bb = 1:P.net.nBus
    li = find(loadBus == bb);
    hasInv = any(P.net.invBus == bb);
    items = {};
    if ~isempty(li)
        [Rp, Rs, X] = load_branches(P.loads(li));
        items{end+1} = {'R', Rp * b.Zb, 0}; %#ok<AGROW>
        if P.loads(li).Q > 0
            items{end+1} = {'RL', Rs * b.Zb, X * b.Lb}; %#ok<AGROW>
        end
    elseif ~hasInv
        items{end+1} = {'R', P.net.rN * b.Zb, 0}; %#ok<AGROW>
    end
    for k = 1:numel(items)
        it  = items{k};
        x0  = 1350 + (k - 1) * 120;
        y0  = 100 + (bb - 1) * 200;
        blk = sprintf('%s/BUS%d_%s%d', mdl, bb, it{1}, k);
        add_block(L.branch, blk, 'Position', [x0 y0 x0+50 y0+90]);
        if strcmp(it{1}, 'R')
            set_params(blk, 'BranchType', 'R', 'Resistance', num2s(it{2}));
        else
            set_params(blk, 'BranchType', 'RL', 'Resistance', num2s(it{2}), ...
                       'Inductance', num2s(it{3}));
        end
        g = sprintf('%s/BUS%d_gnd%d', mdl, bb, k);
        add_block(L.gnd, g, 'Position', [x0+10 y0+120 x0+40 y0+150]);
        for ph = 1:3
            pconnect(mdl, port_of(blk, 'RConn', ph), port_of(g, 'LConn', 1));
        end
        if isempty(busTerm{bb})
            busTerm{bb} = all_ports(blk, 'LConn');
        else
            for ph = 1:3
                pconnect(mdl, busTerm{bb}(ph), port_of(blk, 'LConn', ph));
            end
        end
    end
end

% ---- Optional load step (resistive load switched on through a breaker) ----
if ~isempty(opts.loadStep)
    ls  = opts.loadStep;
    Rst = 1 / ls.dP * b.Zb;            % ohm per phase (Y): P = 3 Vph^2 / R = dP Sb at 1 pu
    brk = sprintf('%s/STEP_brk', mdl);
    add_block(lib_block('breaker'), brk, 'Position', [1350 900 1400 990]);
    set_breaker(brk, ls.t);
    rl = sprintf('%s/STEP_R', mdl);
    add_block(L.branch, rl, 'Position', [1450 900 1500 990]);
    set_params(rl, 'BranchType', 'R', 'Resistance', num2s(Rst));
    g = sprintf('%s/STEP_gnd', mdl);
    add_block(L.gnd, g, 'Position', [1460 1020 1490 1050]);
    for ph = 1:3
        pconnect(mdl, busTerm{ls.bus}(ph), port_of(brk, 'LConn', ph));
        pconnect(mdl, port_of(brk, 'RConn', ph), port_of(rl, 'LConn', ph));
        pconnect(mdl, port_of(rl, 'RConn', ph), port_of(g, 'LConn', 1));
    end
end

% ---- Lines ----
for l = 1:numel(P.lines)
    ln  = P.lines(l);
    blk = sprintf('%s/LINE%d', mdl, l);
    y0  = 100 + (l - 1) * 200;
    add_block(L.branch, blk, 'Position', [1130 y0 1180 y0+90]);
    set_params(blk, 'BranchType', 'RL', 'Resistance', num2s(ln.R * b.Zb), ...
               'Inductance', num2s(ln.L * b.Lb));
    if isempty(busTerm{ln.from}) || isempty(busTerm{ln.to})
        error('GFM:emtBuild', 'Line %d connects a bus that has no element.', l);
    end
    for ph = 1:3
        pconnect(mdl, busTerm{ln.from}(ph), port_of(blk, 'LConn', ph));
        pconnect(mdl, port_of(blk, 'RConn', ph), busTerm{ln.to}(ph));
    end
end

% ---- Scope and tidy layout ----
if opts.scopes
    add_scopes(mdl, P, opts.Tsim);
end
if opts.tidy
    try
        tidy_layout(mdl, P);
    catch ME
        warning('GFM:emtTidy', ['Could not group the blocks into subsystems (%s). ' ...
                'The model is kept flat; it still simulates correctly.'], ME.message);
    end
end

if opts.save
    if ~exist(opts.folder, 'dir')
        mkdir(opts.folder);
    end
    save_system(mdl, fullfile(opts.folder, [mdl '.slx']));
end
if opts.open
    open_system(mdl);
end
end

% =========================================================================
function add_scopes(mdl, P, Tsim)
% Four scopes, one per quantity, each showing every inverter:
% Scope_Frequency_Hz, Scope_P_pu, Scope_Q_pu, Scope_Vc_pu.
n   = P.nInv;
qty = {'f', 'P', 'Q', 'V'};
scN = {'Scope_Frequency_Hz', 'Scope_P_pu', 'Scope_Q_pu', 'Scope_Vc_pu'};
ttl = {'Frequency [Hz]', 'P [pu]', 'Q [pu]', '|v_c| [pu]'};
yS  = 120 + 320 * n;                      % below the inverters
for k = 1:4
    yk = yS + (k - 1) * 80;
    add_block('simulink/Signal Routing/Mux', sprintf('%s/MUX_%s', mdl, qty{k}), ...
              'Inputs', num2str(n), 'Position', [700 yk 710 yk+50]);
    sc = [mdl '/' scN{k}];
    add_block('simulink/Sinks/Scope', sc, 'Position', [780 yk 830 yk+50]);
    add_line(mdl, sprintf('MUX_%s/1', qty{k}), [scN{k} '/1'], 'autorouting', 'on');
    configure_scope(sc, ttl{k}, Tsim);
end
for i = 1:n
    nm = sprintf('INV%d', i);
    y0 = yS + (i - 1) * 140;
    add_block('simulink/Signal Routing/Demux', [mdl '/' nm '_meas_demux'], ...
              'Outputs', '5', 'Position', [420 y0 430 y0+110]);
    add_line(mdl, [nm '_control/2'], [nm '_meas_demux/1'], 'autorouting', 'on');
    add_block('simulink/Math Operations/Gain', [mdl '/' nm '_fHz'], ...
              'Gain', num2s(P.base.fb), 'Position', [500 y0 540 y0+25]);
    add_line(mdl, [nm '_meas_demux/1'], [nm '_fHz/1'], 'autorouting', 'on');
    h = add_line(mdl, [nm '_fHz/1'], sprintf('MUX_f/%d', i), 'autorouting', 'on');
    set_param(h, 'Name', nm);
    for k = 2:4
        h = add_line(mdl, sprintf('%s_meas_demux/%d', nm, k), sprintf('MUX_%s/%d', qty{k}, i), ...
                     'autorouting', 'on');
        set_param(h, 'Name', nm);
    end
    add_block('simulink/Sinks/Terminator', [mdl '/' nm '_theta_end'], ...
              'Position', [500 y0+90 520 y0+110]);
    add_line(mdl, [nm '_meas_demux/5'], [nm '_theta_end/1'], 'autorouting', 'on');
end
end

function tidy_layout(mdl, P)
% Group each inverter and each load into one block, then auto-arrange.
parts = {'_control', '_delay', '_demux', '_srca', '_srcb', '_srcc', '_gnd_src', ...
         '_VI_filter', '_Lf', '_Cf', '_gnd_Cf', '_VI_out'};
for i = 1:P.nInv
    nm = sprintf('INV%d', i);
    group_blocks(mdl, strcat([mdl '/' nm], parts), nm);
end
for bb = 1:P.net.nBus
    names = find_system(mdl, 'SearchDepth', 1, 'Regexp', 'on', 'Name', sprintf('^BUS%d_', bb));
    if ~isempty(names)
        group_blocks(mdl, names, sprintf('LOAD%d', bb));
    end
end
try
    Simulink.BlockDiagram.arrangeSystem(mdl);
catch
end
end

function group_blocks(mdl, paths, newName)
% Put the blocks in paths into one new subsystem called newName.
h = zeros(1, numel(paths));
for k = 1:numel(paths)
    h(k) = get_param(paths{k}, 'Handle');
end
before = find_system(mdl, 'SearchDepth', 1, 'BlockType', 'SubSystem');
Simulink.BlockDiagram.createSubsystem(h);
after  = find_system(mdl, 'SearchDepth', 1, 'BlockType', 'SubSystem');
newSub = setdiff(after, before);
if numel(newSub) ~= 1
    error('GFM:emtTidy', 'Grouping the blocks of %s failed.', newName);
end
set_param(newSub{1}, 'Name', newName);
end

function configure_scope(sc, ttl, Tsim)
% Optional cosmetics (title, legend, grid). The scope works without them;
% an option missing in some MATLAB version is simply skipped.
try
    c = get_param(sc, 'ScopeConfiguration');
catch
    return
end
try c.Title = ttl; catch, end
try c.ShowLegend = true; catch, end
try c.ShowGrid = true; catch, end
try c.TimeSpan = num2s(Tsim); catch, end
try c.DataLoggingLimitDataPoints = false; catch, end
try c.AxesScaling = 'Auto'; catch, end
end

function build_controller(ctrl, P, eq, lay, i, pos)
% Control subsystem: inputs v_abc [V], if_abc [A], io_abc [A], [J; D];
% outputs vm_abc [V] (before the delay) and meas = [omega P Q |vc| theta].
add_block('simulink/Ports & Subsystems/Subsystem', ctrl, 'Position', pos);
delete_line(ctrl, 'In1/1', 'Out1/1');
delete_block([ctrl '/In1']);
delete_block([ctrl '/Out1']);

add_block('simulink/Sources/In1',  [ctrl '/vabc'],   'Position', [20 40 50 54]);
add_block('simulink/Sources/In1',  [ctrl '/if_abc'], 'Position', [20 90 50 104]);
add_block('simulink/Sources/In1',  [ctrl '/io_abc'], 'Position', [20 140 50 154]);
add_block('simulink/Sources/In1',  [ctrl '/JD'],     'Position', [20 190 50 204]);
add_block('simulink/Sinks/Out1',   [ctrl '/vm_abc'], 'Position', [520 60 550 74]);
add_block('simulink/Sinks/Out1',   [ctrl '/meas'],   'Position', [520 160 550 174]);

% Controller states: [theta; omega; x_w; q_f; phi_d; phi_q; gam_d; gam_q]
s  = lay.subs{i};
o  = double(~s.isRef);
xc0 = [0; eq.x(s.ix((1:7) + o))];
if ~s.isRef
    xc0(1) = eq.x(s.ix(1));                 % theta_i(0) = delta_i
end
prm = [vsm_param_vector(P.inv(i)); P.base.Vpk; P.base.Ipk; P.base.wb];

add_block('simulink/Continuous/Integrator', [ctrl '/states'], ...
          'InitialCondition', mat2str(xc0, 17), 'Position', [380 250 420 280]);
add_block('simulink/Sources/Constant', [ctrl '/prm'], ...
          'Value', mat2str(prm, 17), 'Position', [80 240 140 270]);
add_block('simulink/User-Defined Functions/MATLAB Function', [ctrl '/law'], ...
          'Position', [240 30 400 230]);
set_law_code([ctrl '/law']);

add_line(ctrl, 'states/1', 'law/1', 'autorouting', 'on');
add_line(ctrl, 'vabc/1',   'law/2', 'autorouting', 'on');
add_line(ctrl, 'if_abc/1', 'law/3', 'autorouting', 'on');
add_line(ctrl, 'io_abc/1', 'law/4', 'autorouting', 'on');
add_line(ctrl, 'JD/1',     'law/5', 'autorouting', 'on');
add_line(ctrl, 'prm/1',    'law/6', 'autorouting', 'on');
add_line(ctrl, 'law/1',    'states/1', 'autorouting', 'on');
add_line(ctrl, 'law/2',    'vm_abc/1', 'autorouting', 'on');
add_line(ctrl, 'law/3',    'meas/1',   'autorouting', 'on');
end

function set_law_code(blk)
% Put the control-law code into the MATLAB Function block.
code = {
'function [dxc, vm_abc, meas] = law(xc, vabc, if_abc, io_abc, JD, prm)'
'%#codegen'
'% Calls vsm_control.m: the same control law as the MATLAB model.'
'pv  = prm(1:end - 3);       % 16 entries, or 18 with the current limiter (S03)'
'Vpk = prm(end - 2);'
'Ipk = prm(end - 1);'
'wb  = prm(end);'
'th  = xc(1);'
'xs  = [xc(2); xc(3); xc(4); xc(5); xc(6); xc(7); xc(8)];'
'vc  = park(vabc / Vpk, th);'
'iff = park(if_abc / Ipk, th);'
'io  = park(io_abc / Ipk, th);'
'if numel(JD) >= 3'
'    pv(1) = pv(1) + JD(3);   % dispatch change dPref (disturbance input)'
'end'
'[dxs, vmref] = vsm_control(xs, vc, iff, io, 1 / JD(1), JD(2), pv);'
'dxc = [wb * xs(1); dxs];'
'vm_abc = Vpk * ipark(vmref, th);'
'meas = [xs(1); vc(1)*io(1) + vc(2)*io(2); vc(2)*io(1) - vc(1)*io(2); ...'
'        sqrt(vc(1)^2 + vc(2)^2); th];'
'end'
''
'function xdq = park(xabc, th)'
'% Amplitude-invariant Park transform, d axis at angle th.'
'a = 2*pi/3;'
'xdq = (2/3) * [ cos(th)*xabc(1) + cos(th - a)*xabc(2) + cos(th + a)*xabc(3); ...'
'               -sin(th)*xabc(1) - sin(th - a)*xabc(2) - sin(th + a)*xabc(3)];'
'end'
''
'function xabc = ipark(xdq, th)'
'a = 2*pi/3;'
'xabc = [cos(th)*xdq(1)     - sin(th)*xdq(2); ...'
'        cos(th - a)*xdq(1) - sin(th - a)*xdq(2); ...'
'        cos(th + a)*xdq(1) - sin(th + a)*xdq(2)];'
'end'
};
rt = sfroot;
ch = rt.find('-isa', 'Stateflow.EMChart', 'Path', blk);
if isempty(ch)
    error('GFM:emtBuild', 'Could not access the MATLAB Function block %s.', blk);
end
ch.Script = strjoin(code', newline);
end

% =========================================================================
function p = lib_block(key)
% Library path of a Specialized Power Systems block, robust to library layout.
switch key
    case 'powergui'
        cands = {'powerlib/powergui', 'sps_lib/powergui'};
        name  = 'powergui';
    case 'branch'
        cands = {'powerlib/Elements/Three-Phase Series RLC Branch', ...
                 'sps_lib/Passives/Three-Phase Series RLC Branch', ...
                 'sps_lib/Power Grid Elements/Three-Phase Series RLC Branch'};
        name  = 'Three-Phase Series RLC Branch';
    case 'vimeas'
        cands = {'powerlib/Measurements/Three-Phase V-I Measurement', ...
                 'sps_lib/Sensors and Measurements/Three-Phase V-I Measurement', ...
                 'sps_lib/Measurements/Three-Phase V-I Measurement'};
        name  = 'Three-Phase V-I Measurement';
    case 'cvs'
        cands = {'powerlib/Electrical Sources/Controlled Voltage Source', ...
                 'sps_lib/Sources/Controlled Voltage Source'};
        name  = 'Controlled Voltage Source';
    case 'ground'
        cands = {'powerlib/Elements/Ground', 'sps_lib/Utilities/Ground', ...
                 'sps_lib/Passives/Ground'};
        name  = 'Ground';
    case 'bridge'
        cands = {'powerlib/Power Electronics/Universal Bridge', ...
                 'sps_lib/Power Electronics/Universal Bridge'};
        name  = 'Universal Bridge';
    case 'dcsrc'
        cands = {'powerlib/Electrical Sources/DC Voltage Source', ...
                 'sps_lib/Sources/DC Voltage Source'};
        name  = 'DC Voltage Source';
    case 'breaker'
        cands = {'powerlib/Elements/Three-Phase Breaker', ...
                 'sps_lib/Power Grid Elements/Three-Phase Breaker', ...
                 'sps_lib/Switches and Breakers/Three-Phase Breaker'};
        name  = 'Three-Phase Breaker';
    otherwise
        error('GFM:emtBuild', 'Unknown block key "%s".', key);
end
for k = 1:numel(cands)
    try
        if getSimulinkBlockHandle(cands{k}, true) > 0
            p = cands{k};
            return
        end
    catch
    end
end
libs = {'powerlib', 'sps_lib'};
for k = 1:numel(libs)
    try
        load_system(libs{k});
        hits = find_system(libs{k}, 'FollowLinks', 'on', 'LookUnderMasks', 'none', 'Name', name);
        if ~isempty(hits)
            [~, j] = min(cellfun(@numel, hits));
            p = hits{j};
            return
        end
    catch
    end
end
error('GFM:emtBuild', ['Block "%s" not found in the Specialized Power Systems library. ' ...
      'Is Simscape Electrical installed? Type powerlib to open the library.'], name);
end

function set_params(blk, varargin)
% set_param with a helpful error that lists the block's real parameter names.
for k = 1:2:numel(varargin)
    try
        set_param(blk, varargin{k}, varargin{k+1});
    catch ME
        dp = fieldnames(get_param(blk, 'DialogParameters'));
        error('GFM:emtBuild', 'Could not set %s = %s on %s:\n%s\nAvailable parameters: %s', ...
              varargin{k}, varargin{k+1}, blk, ME.message, strjoin(dp', ', '));
    end
end
end

function [plus, minus] = cvs_terminals(blk, plusPort)
% The two electrical terminals of a Controlled Voltage Source.
ph   = get_param(blk, 'PortHandles');
phys = [ph.LConn, ph.RConn];
if numel(phys) ~= 2
    error('GFM:emtBuild', 'Controlled Voltage Source: expected 2 electrical ports, found %d.', ...
          numel(phys));
end
plus  = phys(plusPort);
minus = phys(3 - plusPort);
end

function h = port_of(blk, side, k)
ph = get_param(blk, 'PortHandles');
h  = ph.(side)(k);
end

function h = all_ports(blk, side)
ph = get_param(blk, 'PortHandles');
h  = ph.(side)(1:3);
end

function pconnect(sys, h1, h2)
add_line(sys, h1, h2, 'autorouting', 'on');
end

function s = num2s(v)
s = sprintf('%.12g', v);
end

% =========================================================================
function build_switching_stage(mdl, nm, L, y0, Vdc, fsw, gC, vi1)
% Switching-level two-level VSC: split DC link (2 x Vdc/2, midpoint
% grounded), Universal Bridge with IGBT/diodes, sine-triangle PWM.
% The delayed modulation voltage vm_abc [V] becomes the modulation index
% m = vm / (Vdc/2), compared with a triangular carrier in [-1, 1] whose
% valley is at t = 0 (so the 2 f_sw sampling hits the ripple average).
br = [mdl '/' nm '_bridge'];
add_block(L.bridge, br, 'Position', [470 y0 520 y0+150]);
set_bridge(br);
dc1 = [mdl '/' nm '_Vdc1'];
dc2 = [mdl '/' nm '_Vdc2'];
add_block(L.dcsrc, dc1, 'Position', [400 y0+160 430 y0+200]);
add_block(L.dcsrc, dc2, 'Position', [400 y0+220 430 y0+260]);
set_params(dc1, 'Amplitude', num2s(Vdc / 2));
set_params(dc2, 'Amplitude', num2s(Vdc / 2));
% physical ports: the side with three ports is A B C, the side with two is + -
ph = get_param(br, 'PortHandles');
if numel(ph.LConn) == 3
    acP = ph.LConn;  dcP = ph.RConn;
else
    acP = ph.RConn;  dcP = ph.LConn;
end
[p1, n1] = dc_terminals(dc1);
[p2, n2] = dc_terminals(dc2);
% Port order checked in R2024b (swdiag, 29-Nov-2026): with RConn(1) on the
% upper source the antiparallel diodes shorted the DC link (all outputs 0),
% so RConn(2) of the Universal Bridge is its + terminal here.
pconnect(mdl, dcP(2), p1);           % bridge + to upper source +
pconnect(mdl, n1, p2);               % midpoint
pconnect(mdl, n1, port_of(gC, 'LConn', 1));
pconnect(mdl, n2, dcP(1));           % lower source - to bridge -
for k = 1:3
    pconnect(mdl, acP(k), port_of(vi1, 'LConn', k));
end
% PWM: m = sat(vm / (Vdc/2)), gates [a+ a- b+ b- c+ c-]
pw = [mdl '/' nm '_pwm'];
add_block('simulink/Ports & Subsystems/Subsystem', pw, 'Position', [400 y0 440 y0+60]);
delete_line(pw, 'In1/1', 'Out1/1');
set_param([pw '/In1'], 'Name', 'vm_abc');
set_param([pw '/Out1'], 'Name', 'gates');
add_block('simulink/Math Operations/Gain', [pw '/norm'], 'Gain', num2s(2 / Vdc), ...
          'Position', [80 20 120 50]);
add_block('simulink/Discontinuities/Saturation', [pw '/sat'], 'UpperLimit', '1', ...
          'LowerLimit', '-1', 'Position', [150 20 190 50]);
Tsw = 1 / fsw;
add_block('simulink/Sources/Repeating Sequence', [pw '/carrier'], ...
          'rep_seq_t', mat2str([0 Tsw/2 Tsw], 12), 'rep_seq_y', '[-1 1 -1]', ...
          'Position', [150 90 190 120]);
add_block('simulink/Logic and Bit Operations/Relational Operator', [pw '/cmp'], ...
          'Operator', '>', 'Position', [230 30 260 110]);
add_block('simulink/Signal Attributes/Data Type Conversion', [pw '/up'], ...
          'OutDataTypeStr', 'double', 'Position', [290 30 330 60]);
add_block('simulink/Math Operations/Bias', [pw '/inv'], 'Bias', '0', 'Position', [290 90 330 120]);
add_block('simulink/Math Operations/Gain', [pw '/neg'], 'Gain', '-1', 'Position', [350 90 380 120]);
add_block('simulink/Math Operations/Bias', [pw '/one'], 'Bias', '1', 'Position', [400 90 430 120]);
add_block('simulink/Signal Routing/Mux', [pw '/inter'], 'Inputs', '2', ...
          'Position', [460 30 470 120]);
add_block('simulink/Signal Routing/Selector', [pw '/order'], 'IndexOptions', 'Index vector (dialog)', ...
          'Indices', '[1 4 2 5 3 6]', 'InputPortWidth', '6', 'Position', [500 50 540 100]);
add_line(pw, 'vm_abc/1', 'norm/1', 'autorouting', 'on');
add_line(pw, 'norm/1', 'sat/1', 'autorouting', 'on');
add_line(pw, 'sat/1', 'cmp/1', 'autorouting', 'on');
add_line(pw, 'carrier/1', 'cmp/2', 'autorouting', 'on');
add_line(pw, 'cmp/1', 'up/1', 'autorouting', 'on');
add_line(pw, 'up/1', 'inv/1', 'autorouting', 'on');
add_line(pw, 'inv/1', 'neg/1', 'autorouting', 'on');
add_line(pw, 'neg/1', 'one/1', 'autorouting', 'on');
add_line(pw, 'up/1', 'inter/1', 'autorouting', 'on');
add_line(pw, 'one/1', 'inter/2', 'autorouting', 'on');
add_line(pw, 'inter/1', 'order/1', 'autorouting', 'on');
add_line(pw, 'order/1', 'gates/1', 'autorouting', 'on');
add_line(mdl, [nm '_delay/1'], [nm '_pwm/1'], 'autorouting', 'on');
add_line(mdl, [nm '_pwm/1'], [nm '_bridge/1'], 'autorouting', 'on');
end

function set_bridge(br)
% Universal Bridge: 3 arms, IGBT/diodes, small on-resistance, resistive
% snubbers (needed by the discrete solver), no forward voltage drops.
tries = {{'Arms', '3'}, {'Device', 'IGBT / Diodes'}, {'Ron', '1e-3'}, ...
         {'SnubberResistance', '1e5'}, {'SnubberCapacitance', 'inf'}, ...
         {'ForwardVoltages', '[0 0]'}, {'GTOparameters', '[1e-6 2e-6]'}};
for k = 1:numel(tries)
    try
        set_param(br, tries{k}{1}, tries{k}{2});
    catch ME
        if any(strcmp(tries{k}{1}, {'Arms', 'Device', 'Ron'}))
            dp = fieldnames(get_param(br, 'DialogParameters'));
            error('GFM:emtBuild', 'Universal Bridge: could not set %s (%s). Parameters: %s', ...
                  tries{k}{1}, ME.message, strjoin(dp', ', '));
        end
    end
end
end

function [plus, minus] = dc_terminals(blk)
ph   = get_param(blk, 'PortHandles');
phys = [ph.LConn, ph.RConn];
plus  = phys(1);
minus = phys(2);
end

function set_breaker(brk, tOn)
% Three-phase breaker, initially open, closes all phases at tOn.
pairs = {{'InitialState', 'open'}, {'SwitchA', 'on'}, {'SwitchB', 'on'}, {'SwitchC', 'on'}, ...
         {'SwitchTimes', mat2str(tOn)}, {'External', 'off'}, {'BreakerResistance', '1e-3'}, ...
         {'SnubberResistance', '1e6'}, {'SnubberCapacitance', 'inf'}, {'Measurements', 'None'}};
for k = 1:numel(pairs)
    try
        set_param(brk, pairs{k}{1}, pairs{k}{2});
    catch
    end
end
end
