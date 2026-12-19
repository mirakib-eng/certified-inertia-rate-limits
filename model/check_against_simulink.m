function linCheck = check_against_simulink(cfg, P, net, eq) %#ok<INUSL>
%CHECK_AGAINST_SIMULINK  Compare the MATLAB model with the Simulink EMT model.
%
%   linCheck = check_against_simulink(cfg, P, net, eq)
%
%   Runs only when opts.useSimulink = true. An abc EMT model has a periodic
%   steady state, so instead of linearize() it compares the operating
%   point the EMT model settles to with the MATLAB equilibrium:
%   frequency, P, Q, |v_c| of every inverter, and the angles delta_i.
%   The EMT network is built from physical circuit blocks, so this is an
%   independent check of the network equations, dq frames and per-unit
%   scaling (only the control law, vsm_control.m, is shared).
%
%   1. Builds the model twice for 0.5 s, one per Controlled Voltage Source
%      polarity, and keeps the one whose voltages settle near 1 pu.
%   2. Runs it for cfg.emt.Tsim seconds and averages the last cfg.emt.Tavg s.
%   The final model is saved as simulink/GFM_microgrid.slx.
%
%   OUTPUT
%     linCheck.settled      true if the EMT model reached a steady state
%     linCheck.maxErr       largest difference (pu for P, Q, V; Hz; rad)
%     linCheck.table        EMT and model values side by side
%     linCheck.cvsPlusPort  polarity that worked (set it in build options)
%     linCheck.simTime_s    wall-clock time of the long run

folder = fullfile(cfg.root, 'simulink');
base   = struct('maxStep', cfg.emt.maxStep, 'relTol', cfg.emt.relTol, 'folder', folder);

% ---- 1. Find the source polarity that works ----
plusPort = [];
lastErr  = [];
for pp = [2 1]
    o = base;
    o.Tsim = 0.5;
    o.cvsPlusPort = pp;
    o.save = false;
    o.scopes = false;          % quick test: no scope, flat layout
    o.tidy = false;
    mdl = build_GFM_microgrid(P, eq, o);
    try
        out = sim(mdl);
        r   = emt_values(out, P, 0.1);
        ok  = all(isfinite(r.V)) && all(r.V > 0.8 & r.V < 1.2);
    catch ME
        ok = false;
        lastErr = ME;
    end
    close_system(mdl, 0);
    if ok
        plusPort = pp;
        break
    end
end
if isempty(plusPort)
    if ~isempty(lastErr)
        error('GFM:emt', 'The EMT model failed with both source polarities. Last error:\n%s', ...
              lastErr.message);
    end
    log_msg(cfg, '   EMT model: voltages did not settle near 1 pu with either source polarity.');
    linCheck = struct('settled', false, 'maxErr', Inf, 'table', struct(), ...
                      'cvsPlusPort', NaN, 'simTime_s', NaN);
    return
end

% ---- 2. Full run and comparison ----
o = base;
o.Tsim = cfg.emt.Tsim;
o.cvsPlusPort = plusPort;
o.save = true;
mdl = build_GFM_microgrid(P, eq, o);
t0  = tic;
out = sim(mdl);
simTime = toc(t0);
close_system(mdl, 0);
r = emt_values(out, P, cfg.emt.Tavg);

sm = eq.summary;
T.f_emt     = r.f;              T.f_model     = eq.fStar * ones(1, P.nInv);
T.P_emt     = r.P;              T.P_model     = sm.invP;
T.Q_emt     = r.Q;              T.Q_model     = sm.invQ;
T.V_emt     = r.V;              T.V_model     = sm.invV;
T.delta_emt = r.delta;          T.delta_model = sm.invDelta;
errs = [abs(T.f_emt - T.f_model), abs(T.P_emt - T.P_model), abs(T.Q_emt - T.Q_model), ...
        abs(T.V_emt - T.V_model), abs(T.delta_emt - T.delta_model)];

linCheck.settled     = r.settled;
linCheck.maxErr      = max(errs);
linCheck.table       = T;
linCheck.cvsPlusPort = plusPort;
linCheck.simTime_s   = simTime;

log_msg(cfg, '   EMT model (source polarity %d), %.0f s simulated in %.0f s:', ...
        plusPort, cfg.emt.Tsim, simTime);
for i = 1:P.nInv
    log_msg(cfg, ['   inverter %d  EMT: f %.4f Hz, P %.4f, Q %.4f, |V| %.4f, delta %+.4f' ...
                  '  | model: %.4f, %.4f, %.4f, %.4f, %+.4f'], i, ...
            T.f_emt(i), T.P_emt(i), T.Q_emt(i), T.V_emt(i), T.delta_emt(i), ...
            T.f_model(i), T.P_model(i), T.Q_model(i), T.V_model(i), T.delta_model(i));
end
end

% -------------------------------------------------------------------------
function r = emt_values(out, P, Tavg)
% Averages of the logged signals over the last Tavg seconds.
n = P.nInv;
r.f = nan(1, n);  r.P = nan(1, n);  r.Q = nan(1, n);  r.V = nan(1, n);
r.delta = zeros(1, n);
th = cell(1, n);
settled = true;
for i = 1:n
    ts  = out.get(sprintf('meas%d', i));
    t   = ts.Time(:);
    d   = squeeze(ts.Data);
    if size(d, 1) ~= numel(t)
        d = d.';
    end
    sel = t >= t(end) - Tavg;
    r.f(i) = P.base.fb * mean(d(sel, 1));
    r.P(i) = mean(d(sel, 2));
    r.Q(i) = mean(d(sel, 3));
    r.V(i) = mean(d(sel, 4));
    th{i}  = d(sel, 5);
    % steady state: frequency drift over the window below 5 mHz
    settled = settled && abs(d(find(sel, 1, 'last'), 1) - d(find(sel, 1), 1)) * P.base.fb < 5e-3;
end
for i = 2:n
    k  = min(numel(th{i}), numel(th{1}));
    dd = th{i}(end-k+1:end) - th{1}(end-k+1:end);
    r.delta(i) = mean(angle(exp(1j * dd)));
end
r.settled = settled;
end
