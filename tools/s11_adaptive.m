function O = s11_adaptive(caseName)
%S11_ADAPTIVE  Review item S11: legitimate FAST adaptive inertia vs the
%   screening module.
%
%   Law: bang-bang alternating inertia (Alipoor et al.): large J while the
%   unit accelerates away from nominal (dw * dw/dt > 0), small J while it
%   returns. J in {J0/2, 3 J0} (ratio 6), smoothed with tanh so the ODE
%   solver can follow it. The sign of dw/dt does not depend on J (q > 0),
%   so the law is evaluated from the state without an algebraic loop.
%   Event: design load step P.gridCode.dPmax at t = 1 s, nominal D.
%
%   Cases
%     fixed J0                      baseline
%     law, no module                the intended benefit
%     law through the module at gamma = deployed, x4, x16 and gammaCert
%         (rate limit modelled as dJ/dt = gamma tanh((J* - J)/0.01))
%     law with D lowered            the law itself, attacker on D only
%     INVERTED law, no module, D low   a compromised adaptive-inertia channel
%     INVERTED law through the module (deployed gamma), D low
%   plus the budget table of Phase 2 (gamma vs dtMax vs Tc): which budgets
%   the sampled-data condition (Corollary 2 / S02) still admits.
%
%   OUTPUT results/<case>/s11.mat, log results/s11_log_<case>.txt

root = fileparts(fileparts(mfilename('fullpath')));
sub = {'config', 'model', 'pipeline', 'phase1', 'phase2', 'phase3', 'phase4', 'phase5', 'utils', 'tools'};
for s = 1:numel(sub)
    addpath(fullfile(root, sub{s}));
end
co  = struct('caseName', caseName, 'phases', 0:5, 'dryRun', false, 'forceRerun', false, ...
             'continueAfterFail', false, 'useSimulink', false);
cfg = default_settings(co, root);
cfg.quiet = true;
P   = feval(['params_' caseName]);
diary(fullfile(root, 'results', ['s11_log_' caseName '.txt']));
cl = onCleanup(@() diary('off'));
M  = load_phase(cfg, 0);
R2 = load_phase(cfg, 2);
R5 = load_phase(cfg, 5);
lim = R5.limits;
lay = M.net.lay;
xs  = M.eq.x(:);
nI  = P.nInv;
J0  = [P.inv.J0];
Dn  = [P.inv.D];
Dlo = arrayfun(@(q) q.Dbox(1), P.inv);
Jb  = lim.Jbox;
Jlo = max(J0 / 2, Jb(:, 1)');
Jhi = min(3 * J0, Jb(:, 2)');
gDep = lim.gamma(:)';
gCert = R2.gammaCert(:)';
fprintf('\n=== S11 legitimate adaptive inertia: %s ===\n', caseName);
fprintf('   law: bang-bang, J in [%s] s; deployed gamma %s s/s, stability-certified gamma %s s/s\n', ...
        mat2str([Jlo(1) Jhi(1)], 3), mat2str(gDep, 3), mat2str(gCert, 3));

% budget table: which budgets keep dtMax >= Tc (Phase 2 trade-off)
Tc = cfg.screen.Tc;
if isfield(R2, 'tradeoff') && ~isempty(R2.tradeoff)
    tr = R2.tradeoff;
    for k = 1:size(tr, 1)
        fprintf('   budget t = %4.0f: gamma %.3g s/s, dtMax %.3g us (Tc %.0f us: %s), alpha %.3g, dPmax_cert %.3g pu\n', ...
                tr(k, 1), tr(k, 2), 1e6 * tr(k, 4), 1e6 * Tc, yn(tr(k, 4) >= Tc, 'admitted', 'NOT admitted'), ...
                tr(k, 5), tr(k, 3));
    end
end

% load step
Ps = P;
kL = P.gridCode.stepLoad;
Ps.loads(kL).P = P.loads(kL).P + P.gridCode.dPmax;
layS = network_layout(Ps);
tEv = 1;
T = 12;

cases = {
    struct('name', 'fixed J0',                          'law', 0,  'gamma', [],        'D', Dn)
    struct('name', 'law, no module',                    'law', 1,  'gamma', Inf,       'D', Dn)
    struct('name', 'law + module, deployed gamma',      'law', 1,  'gamma', gDep,      'D', Dn)
    struct('name', 'law + module, 4 x deployed',        'law', 1,  'gamma', 4 * gDep,  'D', Dn)
    struct('name', 'law + module, 16 x deployed',       'law', 1,  'gamma', 16 * gDep, 'D', Dn)
    struct('name', 'law + module, gamma_cert',          'law', 1,  'gamma', gCert,     'D', Dn)
    struct('name', 'law, no module, D lowered',         'law', 1,  'gamma', Inf,       'D', Dlo)
    struct('name', 'INVERTED law, no module, D lowered', 'law', -1, 'gamma', Inf,      'D', Dlo)
    struct('name', 'INVERTED law + module (deployed), D lowered', 'law', -1, 'gamma', gDep, 'D', Dlo)};
rows = {};
for c = 1:numel(cases)
    cs = cases{c};
    m = run_case(P, lay, Ps, layS, xs, cs, J0, Jlo, Jhi, Jb, tEv, T);
    m.name = cs.name;
    rows{end + 1} = m; %#ok<AGROW>
    fprintf(['   %-46s peak |df| %6.3f Hz (final %.3f) | RoCoF(%.1f s) %6.3f Hz/s | settle (+-0.02 Hz) %5.2f s | ' ...
             'J switches %4d | min/max J %.2f/%.2f s | %s\n'], cs.name, m.peakDf, m.finalDf, P.gridCode.Tw, m.rocof, ...
            m.tSettle, m.nSwitch, m.Jmin, m.Jmax, m.status);
end
O = struct('caseName', caseName, 'rows', {rows}, 'Jlo', Jlo, 'Jhi', Jhi, 'gDep', gDep, 'gCert', gCert);
if isfield(R2, 'tradeoff')
    O.tradeoff = R2.tradeoff;
end
save(fullfile(cfg.resultsDir, 's11.mat'), 'O');
end

function m = run_case(P, lay, Ps, layS, xs, cs, J0, Jlo, Jhi, Jb, tEv, T)
nI = numel(J0);
iw = lay.iOmega;
fb = P.base.fb;
s0 = 1e-8;
withJ = cs.law ~= 0 && all(isfinite(cs.gamma));
z0 = xs;
if withJ
    z0 = [xs; J0(:)];
end
opt = odeset('MaxStep', 1e-3, 'RelTol', 1e-6, 'AbsTol', 1e-9);
m = struct('peakDf', NaN, 'finalDf', NaN, 'overshoot', NaN, 'rocof', NaN, 'tSettle', NaN, 'nSwitch', 0, 'Jmin', NaN, 'Jmax', NaN, 'status', 'failed');
try
    [ta, za] = ode15s(@(t, z) rhs(t, z, P, lay, false), [0 tEv], z0, opt);
    [tb, zb] = ode15s(@(t, z) rhs(t, z, Ps, layS, true), [tEv T], za(end, :)', opt);
catch ME
    m.status = ['failed: ' ME.message];
    return
end
t = [ta; tb(2:end)];
z = [za; zb(2:end, :)];
if t(end) < 0.999 * T || any(~isfinite(z(:)))
    m.status = 'diverged';
    return
end
tg = (0:1e-3:T)';
zg = interp1(t, z, tg);
df = fb * (zg(:, iw) - xs(iw)');            % deviation from the operating point before the step
dfa = max(abs(df), [], 2);
w = tg >= tEv;
m.peakDf = max(dfa(w));
fFin = mean(df(tg >= T - 1, :), 1);
m.finalDf = max(abs(fFin));
m.overshoot = max(max(abs(df(w, :) - fFin)) - abs(fFin));
nw = round(P.gridCode.Tw / 1e-3);
fw = df(w, :);
m.rocof = max(max(abs(fw(1 + nw:end, :) - fw(1:end - nw, :)))) / P.gridCode.Tw;
fEnd = mean(df(tg >= T - 1, :), 1);
bad = find(max(abs(df - fEnd), [], 2) > 0.02 & w, 1, 'last');
if isempty(bad)
    m.tSettle = 0;
else
    m.tSettle = tg(bad) - tEv;
end
osc = max(max(abs(df(tg >= T - 1, :) - fEnd)));
if osc > 0.05
    m.status = sprintf('NOT settled (ripple %.2f Hz at the end)', osc);
else
    m.status = 'settles';
end
% J trajectory
Jt = zeros(numel(tg), nI);
for k = 1:numel(tg)
    Jt(k, :) = jval(tg(k), zg(k, :)', tg(k) >= tEv);
end
m.Jmin = min(Jt(:));
m.Jmax = max(Jt(:));
mid = (Jlo + Jhi) / 2;
hiSide = Jt > mid;
m.nSwitch = sum(sum(abs(diff(hiSide)) > 0));

    function J = jval(t, z, after)
        if cs.law == 0 || ~after
            J = J0;
        elseif withJ
            J = z(numel(xs) + 1:end)';
        else
            J = target(t, z(1:numel(xs)), Ps, layS);
        end
    end

    function Jo = target(t, x, Pp, ll)
        f0 = vsm_nonlinear(t, x, [J0(:), cs.D(:)], Pp, ll);
        sg = (x(iw) - xs(iw)) .* f0(iw);         % sign of dw * dw/dt, dw from the operating point (independent of J)
        a = tanh(cs.law * sg / s0);
        Jo = ((Jlo + Jhi) / 2 + (Jhi - Jlo) / 2 .* a(:)');
    end

    function dz = rhs(t, z, Pp, ll, on)
        x = z(1:numel(xs));
        if cs.law == 0 || (~on && ~withJ)
            J = J0;
            dz = vsm_nonlinear(t, x, [J(:), cs.D(:)], Pp, ll);
        elseif ~withJ
            J = target(t, x, Pp, ll);
            dz = vsm_nonlinear(t, x, [J(:), cs.D(:)], Pp, ll);
        else
            J = z(numel(xs) + 1:end)';
            Jc = min(max(J, Jb(:, 1)'), Jb(:, 2)');
            dx = vsm_nonlinear(t, x, [Jc(:), cs.D(:)], Pp, ll);
            if on
                Jtg = target(t, x, Pp, ll);
                dJ = cs.gamma .* tanh((Jtg - J) / 0.01);
            else
                dJ = zeros(1, numel(J0));
            end
            dz = [dx; dJ(:)];
        end
    end
end

function s = yn(b, a, c)
if b
    s = a;
else
    s = c;
end
end
