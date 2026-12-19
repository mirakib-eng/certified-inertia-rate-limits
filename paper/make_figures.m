%MAKE_FIGURES  Figures and tables for the paper from the saved phase results.
%
%   Run from the GFM_RateCert folder after main_run_all:
%       addpath(genpath(pwd))
%       make_figures
%
%   Reads results/<case>/phase0..5.mat for every case in OPTIONS.cases
%   (a case with missing phases is skipped) and writes to results/paper/:
%
%     fig_stability_map    frozen stability over (J1, J2), worst damping
%                          corner, 2-inverter case                        (Fig. R3)
%     fig_floquet_map      largest Floquet multiplier of an all-in-phase J
%                          square wave at the attacked damping            (Fig. R4)
%     fig_attack_defence   strongest coordinated attack on the nonlinear
%                          model, without and with the screening module,
%                          and the commanded vs applied J (simulated here) (Fig. R5)
%     fig_rates            deployed, certified and destabilising rates     (Fig. R8)
%     fig_theorem3         Theorem 3 bounds vs simulated peaks             (Fig. R11)
%     fig_scaling          run time per phase for each test system
%     table_results        main results per test system
%     table_attacks        attack replays without / with the module
%     table_baselines      proposed budget vs baselines
%     table_robustness     robustness scenarios and Tc sweep
%     table_decentral      decentralisation test (negative result)
%     table_params         parameters with sources (Table R3)
%     table_cigre          CIGRE feeder: loads and inverter placement
%
%   Figures: .pdf (vector) and .png (300 dpi), one IEEE column wide
%   (3.5 in), 8 pt fonts. Tables: .tex (booktabs tabular, paste into a
%   table environment) and .csv (for checking).
%   Colours: blue, orange, aqua, yellow in this fixed order (checked for
%   colour-vision deficiency); every series also has a legend entry.

% ======================= OPTIONS =======================
OPTIONS.cases    = {'2inv', 'cigreLV', 'cigreLV4'};
OPTIONS.labels   = {'2-inv', 'CIGRE 3-inv', 'CIGRE 4-inv'};
OPTIONS.short    = {'2-inv', '3-inv', '4-inv'};   % narrow axes
OPTIONS.mainCase = '2inv';     % case used for the maps and the time-domain figure
OPTIONS.simulate = true;       % simulate fig_attack_defence (1-3 min)
OPTIONS.Tsim     = 6;          % [s]
OPTIONS.outDir   = fullfile('results', 'paper');
% =======================================================

if ~exist(OPTIONS.outDir, 'dir')
    mkdir(OPTIONS.outDir);
end
col.blue   = [37 125 224] / 255;
col.orange = [244 114 48] / 255;
col.aqua   = [0 184 148] / 255;
col.yellow = [242 166 0] / 255;
col.gray   = [0.55 0.55 0.55];
col.text   = [0.10 0.10 0.10];

% ---- Load what exists ----
R = struct([]);
have = false(1, numel(OPTIONS.cases));
for c = 1:numel(OPTIONS.cases)
    d = fullfile('results', OPTIONS.cases{c});
    one = struct();
    ok = true;
    for k = 0:5
        f = fullfile(d, sprintf('phase%d.mat', k));
        if ~exist(f, 'file')
            ok = false;
            break
        end
        tmp = load(f, 'S');
        one.(sprintf('p%d', k)) = tmp.S;
    end
    have(c) = ok;
    if ok
        if isempty(R)
            R = one;
        else
            R(end + 1) = one; %#ok<AGROW>
        end
    else
        fprintf('make_figures: case %s skipped (not all phases saved).\n', OPTIONS.cases{c});
    end
end
if isempty(R)
    error('make_figures: no complete case found under results/. Run main_run_all first.');
end
cases  = OPTIONS.cases(have);
labels = OPTIONS.labels(have);
short  = OPTIONS.short(have);
nC = numel(cases);
mc = find(strcmp(cases, OPTIONS.mainCase), 1);
if isempty(mc)
    mc = 1;
end
fprintf('make_figures: cases %s; main case %s\n', strjoin(cases, ', '), cases{mc});
Pm = R(mc).p0.meta.P;

%% ---- Fig: frozen stability map ----
M1 = R(mc).p1;
try
    if size(M1.scan.Jgrid, 2) == 2
        J1 = unique(M1.scan.Jgrid(:, 1));
        J2 = unique(M1.scan.Jgrid(:, 2));
        Z  = nan(numel(J2), numel(J1));
        for k = 1:size(M1.scan.Jgrid, 1)
            Z(J2 == M1.scan.Jgrid(k, 2), J1 == M1.scan.Jgrid(k, 1)) = M1.scan.maxRealEig(k);
        end
        fig = new_fig(3.5, 2.7);
        imagesc(J1, J2, Z);
        set(gca, 'YDir', 'normal');
        colormap(gca, blue_ramp());
        cb = colorbar;
        cb.Label.String = 'largest real part of eigenvalues (1/s)';
        hold on
        J0 = [Pm.inv.J0];
        plot(J0(1), J0(2), 'o', 'MarkerSize', 6, 'MarkerFaceColor', 'w', ...
             'MarkerEdgeColor', col.text, 'LineWidth', 1);
        text(J0(1), J0(2), '  J_0', 'Color', col.text, 'VerticalAlignment', 'bottom');
        xlabel('J_1 (s)');
        ylabel('J_2 (s)');
        title(sprintf('Every frozen (J, D) is stable: max %.2f 1/s', max(Z(:))), ...
              'FontWeight', 'normal');
        style_axes(gca, false);
        save_fig(fig, OPTIONS.outDir, 'fig_stability_map');
    end
catch err
    fprintf(2, 'make_figures: figure "frozen stability map" skipped: %s\n', err.message);
end

%% ---- Fig: Floquet map ----
try
    fl  = M1.floq;
    fam = find(strcmp(fl.family, 'all in phase'), 1);
    if isempty(fam)
        fam = 1;
    end
    Mm = fl.maxMult{fam};
    lo = min(Mm(:));
    hi = max(max(Mm(:)), 1.05);
    fig = new_fig(3.5, 2.7);
    lf = log10(fl.freqHz);
    imagesc(lf, fl.amp, Mm');
    set(gca, 'YDir', 'normal');
    colormap(gca, diverging_map(lo, hi, 1, col));
    clim([lo hi]);
    cb = colorbar;
    cb.Label.String = 'largest Floquet multiplier \rho';
    hold on
    contour(lf, fl.amp, Mm', [1 1], 'Color', col.text, 'LineWidth', 1);
    plot(log10(fl.worst.f), fl.worst.a, 'p', 'MarkerSize', 9, 'MarkerFaceColor', 'w', ...
         'MarkerEdgeColor', col.text);
    text(log10(fl.worst.f), fl.worst.a, sprintf('\\rho = %.2f  ', fl.worst.rho), ...
         'Color', col.text, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top');
    xt = [0.1 0.3 1 3 10 30];
    set(gca, 'XTick', log10(xt), 'XTickLabel', arrayfun(@num2str, xt, 'UniformOutput', false));
    xlabel('switching frequency of J (Hz)');
    ylabel('J swing / width of the J box');
    title(sprintf('D lowered to %.1f; at nominal D the worst \\rho is %.2f', ...
                  fl.Dattack(1), fl.worstNominalD), 'FontWeight', 'normal');
    style_axes(gca, false);
    save_fig(fig, OPTIONS.outDir, 'fig_floquet_map');
catch err
    fprintf(2, 'make_figures: figure "Floquet map" skipped: %s\n', err.message);
end

%% ---- Fig: attack vs defence (simulated) ----
try
    if OPTIONS.simulate
        fprintf('make_figures: simulating the attack (%.0f s, twice) ...\n', OPTIONS.Tsim);
        sim = simulate_attack(R(mc), OPTIONS.Tsim);
        fig = new_fig(3.5, 3.6);
        tl = tiledlayout(fig, 2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
        ax1 = nexttile(tl);
        semilogy(ax1, sim.t, max(abs(sim.dfU), [], 2), 'Color', col.orange, 'LineWidth', 1);
        hold(ax1, 'on');
        semilogy(ax1, sim.t, max(abs(sim.dfD), [], 2), 'Color', col.blue, 'LineWidth', 1.2);
        yline(ax1, Pm.gridCode.dfMax, ':', 'Color', col.gray, 'LineWidth', 1);
        text(ax1, OPTIONS.Tsim, Pm.gridCode.dfMax, sprintf('limit %.1f Hz ', Pm.gridCode.dfMax), ...
             'Color', col.text, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', 'FontSize', 7);
        ylabel(ax1, 'max_i |\Delta f_i| (Hz)');
        ylim(ax1, [1e-9 1e3]);
        set(ax1, 'YTick', 10.^(-8:2:2));
        legend(ax1, {'without screening module', 'with screening module'}, ...
               'Location', 'east', 'Box', 'off', 'FontSize', 7);
        title(ax1, sprintf('Coordinated attack on J, D lowered to %.1f', sim.D(1)), 'FontWeight', 'normal');
        ax2 = nexttile(tl);
        stairs(ax2, sim.tJ, sim.Jcmd(:, 1), 'Color', col.orange, 'LineWidth', 0.5);
        hold(ax2, 'on');
        plot(ax2, sim.tJ, sim.Jdef(:, 1), 'Color', col.blue, 'LineWidth', 1.5);
        ylabel(ax2, 'J_1 (s)');
        xlabel(ax2, 'time (s)');
        ylim(ax2, [0 9]);
        legend(ax2, {'attacker command', sprintf('applied (\\leq %.1f s/s)', sim.gamma)}, ...
               'Location', 'northoutside', 'NumColumns', 2, 'Box', 'off', 'FontSize', 7);
        linkaxes([ax1 ax2], 'x');
        ax1.XTickLabel = {};
        xlim(ax1, [0 OPTIONS.Tsim]);
        style_axes([ax1 ax2], true);
        save_fig(fig, OPTIONS.outDir, 'fig_attack_defence');
    end
catch err
    fprintf(2, 'make_figures: figure "attack vs defence (simulated)" skipped: %s\n', err.message);
end

%% ---- Fig: rates per test system (dot plot, log scale) ----
try
    Y = nan(nC, 5);   % deployed, certified, local rule, coordinated attack, one-inverter attack
    for c = 1:nC
        Y(c, 1) = max(R(c).p4.alloc.gamma);
        Y(c, 2) = max(R(c).p2.cert.gamma);
        Y(c, 3) = max(R(c).p4.base.kasisRule.gamma);
        Y(c, 4) = R(c).p1.attack.gammaCritCoord;
        g = R(c).p1.attack.gammaCrit;
        Y(c, 5) = min(g(isfinite(g)));
    end
    nm = {'deployed limit', 'certified, whole network', 'local rule [16] (not certified)', ...
          'destabilising, coordinated', 'destabilising, one inverter'};
    mk = {'o', 's', 'x', '^', 'd'};
    cs = {col.blue, col.aqua, col.gray, col.orange, col.yellow};
    fig = new_fig(3.5, 2.6);
    ax = gca;
    hold(ax, 'on');
    for c = 1:nC
        plot(ax, [min(Y(c, :)) max(Y(c, :))], [c c], '-', 'Color', [0.88 0.88 0.88], ...
             'LineWidth', 0.75, 'HandleVisibility', 'off');
    end
    h = gobjects(1, 5);
    for k = 1:5
        if mk{k} == 'x'
            h(k) = plot(ax, Y(:, k), 1:nC, mk{k}, 'Color', cs{k}, 'MarkerSize', 7, 'LineWidth', 1.5);
        else
            h(k) = plot(ax, Y(:, k), 1:nC, mk{k}, 'MarkerSize', 6, 'MarkerFaceColor', cs{k}, ...
                        'MarkerEdgeColor', 'w', 'LineWidth', 0.5);
        end
    end
    set(ax, 'XScale', 'log', 'YTick', 1:nC, 'YTickLabel', labels, 'YDir', 'reverse');
    xlim(ax, [0.2 300]);
    xt = [0.3 1 3 10 30 100 300];
    set(ax, 'XTick', xt, 'XTickLabel', arrayfun(@num2str, xt, 'UniformOutput', false));
    ylim(ax, [0.5 nC + 0.5]);
    xlabel(ax, 'rate of change of inertia |dJ/dt| (s/s)');
    legend(h, nm, 'Location', 'northoutside', 'NumColumns', 2, 'Box', 'off', 'FontSize', 7);
    style_axes(ax, true);
    ax.YGrid = 'off';
    save_fig(fig, OPTIONS.outDir, 'fig_rates');
catch err
    fprintf(2, 'make_figures: figure "rates per test system (dot plot, log scale)" skipped: %s\n', err.message);
end

%% ---- Fig: Theorem 3 bound vs simulated peak ----
try
    fig = new_fig(3.5, 2.5);
    tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    yl = {'peak |\Delta f| (Hz)', 'peak RoCoF (Hz/s)'};
    for q = 1:2
        ax = nexttile(tl);
        V = zeros(nC, 2);
        for c = 1:nC
            V(c, 1) = max(R(c).p3.perf.peakCert(:, q));        % bound for the design step
            V(c, 2) = max(R(c).p5.layers.B.stepPeaks(:, q));   % simulated, worst defended attack
        end
        bb = bar(ax, categorical(short, short), V, 'grouped', 'EdgeColor', 'w', 'LineWidth', 0.5);
        bb(1).FaceColor = col.blue;
        bb(2).FaceColor = col.orange;
        ylabel(ax, yl{q});
        if q == 1
            legend(ax, {'Theorem 3 bound', 'simulated'}, 'Location', 'northoutside', ...
                   'NumColumns', 2, 'Box', 'off', 'FontSize', 7);
        end
        style_axes(ax, true);
        ax.XGrid = 'off';
    end
    title(tl, sprintf('Load step of %.1f pu during the worst defended attack', Pm.gridCode.dPmax), ...
          'FontSize', 8);
    save_fig(fig, OPTIONS.outDir, 'fig_theorem3');
catch err
    fprintf(2, 'make_figures: figure "Theorem 3 bound vs simulated peak" skipped: %s\n', err.message);
end

%% ---- Fig: run time per phase ----
try
    T = zeros(nC, 4);    % attacks (1), certificates (2), allocation (4), checks (0, 3, 5)
    lab2 = cell(1, nC);
    for c = 1:nC
        e = arrayfun(@(k) R(c).(sprintf('p%d', k)).meta.elapsed_s, 0:5) / 60;
        T(c, :) = [e(2), e(3), e(5), e(1) + e(4) + e(6)];
        lab2{c} = sprintf('%s (%d states)', labels{c}, size(R(c).p0.net.Anet0, 1));
    end
    fig = new_fig(3.5, 2.3);
    bs = barh(categorical(lab2, lab2), T, 'stacked', 'EdgeColor', 'w', 'LineWidth', 0.5);
    cs = {col.blue, col.orange, col.aqua, col.yellow};
    for k = 1:4
        bs(k).FaceColor = cs{k};
    end
    set(gca, 'YDir', 'reverse');
    xlabel('run time (min)');
    legend({'Phase 1 attack search', 'Phase 2 certificates', 'Phase 4 allocation', ...
            'Phases 0, 3, 5 checks'}, 'Location', 'northoutside', 'NumColumns', 2, ...
           'Box', 'off', 'FontSize', 7);
    style_axes(gca, true);
    set(gca, 'YGrid', 'off');
    save_fig(fig, OPTIONS.outDir, 'fig_scaling');
catch err
    fprintf(2, 'make_figures: figure "run time per phase" skipped: %s\n', err.message);
end

%% ---- Tables ----
write_tables(R, cases, labels, mc, OPTIONS.outDir);
fprintf('make_figures: figures and tables written to %s\n', OPTIONS.outDir);

% =======================================================================
function fig = new_fig(w, h)
fig = figure('Units', 'inches', 'Position', [1 1 w h], 'Color', 'w');
set(fig, 'DefaultAxesFontSize', 8, 'DefaultTextFontSize', 8, ...
         'DefaultAxesFontName', 'Helvetica', 'DefaultTextFontName', 'Helvetica');
end

function style_axes(ax, withGrid)
for a = ax(:)'
    set(a, 'FontSize', 8, 'Box', 'off', 'TickDir', 'out', 'LineWidth', 0.5, ...
        'XColor', [0.25 0.25 0.25], 'YColor', [0.25 0.25 0.25]);
    a.Title.FontSize = 8;
    if withGrid
        grid(a, 'on');
        a.GridColor = [0.85 0.85 0.85];
        a.GridAlpha = 1;
        a.MinorGridLineStyle = 'none';
    end
end
end

function save_fig(fig, out, name)
exportgraphics(fig, fullfile(out, [name '.pdf']), 'ContentType', 'vector');
exportgraphics(fig, fullfile(out, [name '.png']), 'Resolution', 300);
close(fig);
end

function cm = blue_ramp()
% sequential, one hue: light = most stable, dark = closest to instability
c = [0.86 0.92 0.99; 0.62 0.78 0.96; 0.32 0.60 0.92; 0.13 0.42 0.79; 0.06 0.25 0.52];
cm = interp1(linspace(0, 1, 5), c, linspace(0, 1, 256));
end

function cm = diverging_map(lo, hi, mid, col)
% two hues with a neutral gray at rho = mid: blue below (decays), orange above (grows)
n = 256;
v = linspace(lo, hi, n)';
cm = zeros(n, 3);
gray = [0.93 0.93 0.93];
for k = 1:n
    if v(k) <= mid
        s = (mid - v(k)) / max(mid - lo, eps);
        cm(k, :) = gray + s * (col.blue - gray);
    else
        s = (v(k) - mid) / max(hi - mid, eps);
        cm(k, :) = gray + s * (col.orange - gray);
    end
end
end

function sim = simulate_attack(Rc, T)
% Strongest coordinated attack of phase 1 on the nonlinear model, without
% and with the screening module at the deployed limits (as in run_layers).
P   = Rc.p0.meta.P;
lay = Rc.p0.net.lay;
xs  = Rc.p0.eq.x;
nI  = P.nInv;
D   = Rc.p1.attack.Dattack(:);
best = Rc.p1.attack.best;
pick = numel(best);
for k = 1:numel(best)
    if numel(best(k).targets) == nI
        pick = k;          % attack on all inverters (the coordinated one)
    end
end
at   = best(pick);
Jcmd = @(t) at.Jseq(1 + mod(floor(t / at.dt), size(at.Jseq, 1)), :);
lim  = Rc.p5.limits;
Tc   = Rc.p5.dtBound.Tc;
J0   = [P.inv.J0];
tk   = (0:Tc:T)';
Jk   = zeros(numel(tk), nI);
for i = 1:nI
    lm = struct('Jmin', lim.Jbox(i, 1), 'Jmax', lim.Jbox(i, 2), 'gamma', lim.gamma(i), ...
                'tauMax', lim.tauMax);
    st = screening_init(J0(i), 0);
    for k = 1:numel(tk)
        Jc  = Jcmd(tk(k));
        cmd = struct('valid', true, 'J', Jc(i), 'seq', k, 'timestamp', tk(k), 'macOK', true);
        [Jk(k, i), st] = screening_module(st, cmd, tk(k), lm);
    end
end
Jdef = @(t) Jk(min(numel(tk), 1 + floor(t / Tc)), :);
rs = RandStream('mt19937ar', 'Seed', 7);
u  = randn(rs, numel(xs), 1);
x0 = xs + 1e-3 * u / norm(u);
te = linspace(0, T, 3001)';
iw = lay.iOmega;
sim.t   = te;
sim.dfU = run_one(P, lay, xs, x0, te, iw, @(tt) [Jcmd(tt)', D], min(at.dt / 2, 1e-3));
sim.dfD = run_one(P, lay, xs, x0, te, iw, @(tt) [Jdef(tt)', D], 1e-3);
sim.tJ   = linspace(0, T, 6001)';
sim.Jcmd = cell2mat(arrayfun(@(t) Jcmd(t), sim.tJ, 'UniformOutput', false));
sim.Jdef = cell2mat(arrayfun(@(t) Jdef(t), sim.tJ, 'UniformOutput', false));
sim.D     = D;
sim.gamma = max(lim.gamma);
end

function df = run_one(P, lay, xs, x0, te, iw, cfun, hmax)
% frequency deviation [Hz] of every inverter at the times te (NaN after a failure)
opt = odeset('RelTol', 1e-6, 'AbsTol', 1e-9, 'MaxStep', hmax);
df = nan(numel(te), numel(iw));
try
    [tt, x] = ode15s(@(t, x) vsm_nonlinear(t, x, cfun, P, lay), te, x0, opt);
    df(1:numel(tt), :) = P.base.fb * (x(:, iw) - xs(iw)');
catch err
    fprintf('make_figures: simulation stopped (%s)\n', err.message);
end
end

function write_tables(R, cases, labels, mc, out)
nC = numel(cases);

% ---- main results ----
rows = {
 'States',                                            @(r) sprintf('%d', size(r.p0.net.Anet0, 1));
 'Worst Floquet $\rho$, J switching, nominal $D$',     @(r) sprintf('%.3f', r.p1.floq.worstNominalD);
 'Worst Floquet $\rho$, J switching, $D$ lowered',     @(r) sprintf('%.3f', r.p1.floq.worst.rho);
 'Destabilising rate, one inverter (s/s)',             @(r) sprintf('%.0f', min(finite(r.p1.attack.gammaCrit)));
 'Destabilising rate, coordinated (s/s)',              @(r) sprintf('%.1f', r.p1.attack.gammaCritCoord);
 'Per-inverter (decentralised) certificate',           @(r) yesno(r.p2.decentral.exists, 'exists', 'none (proven)');
 'Certified rate, whole network (s/s)',                @(r) sprintf('%.1f', max(r.p2.cert.gamma));
 'Local rule [16] certified',                          @(r) yesno(r.p4.base.kasisRule.certified, 'yes', 'no');
 'Deployed limit $\gamma$ (s/s)',                      @(r) sprintf('%.2f', max(r.p4.alloc.gamma));
 'Decay rate $\alpha$ (1/s)',                          @(r) sprintf('%.3f', r.p2.certDeploy.alpha);
 'Certified load step (pu)',                           @(r) sprintf('%.3f', r.p3.perf.dPmaxCert);
 'Load step starting inside $\Omega$ (pu)',            @(r) sprintf('%.3f', r.p3.omega.dPOmega);
 '$\Delta t_{\max}$ (ms)',                             @(r) sprintf('%.3f', 1e3 * r.p5.dtBound.dtMax);
 'Attacks stopped by the module',                      @(r) sprintf('%d of %d', sum([r.p5.layers.B.attacks.defStable]), numel(r.p5.layers.B.attacks));
 'Run time, all phases (min)',                         @(r) sprintf('%.0f', total_time(r))};
C = cell(size(rows, 1), nC + 1);
for k = 1:size(rows, 1)
    C{k, 1} = rows{k, 1};
    for c = 1:nC
        C{k, c + 1} = rows{k, 2}(R(c));
    end
end
put_table(C, [{'Quantity'}, labels], fullfile(out, 'table_results'), ...
          'Results per test system (pu on each system''s own base)');

% ---- attacks ----
C = {};
for c = 1:nC
    A = R(c).p5.layers.B.attacks;
    for k = 1:numel(A)
        C(end + 1, :) = {labels{c}, tgt(A(k).targets), A(k).family, ...
            sprintf('%.2f', A(k).undefDfHz), sprintf('%.1e', A(k).defDfHz), ...
            yesno(A(k).undefUnstable, 'unstable', 'stable'), ...
            yesno(A(k).defStable, 'stable', 'UNSTABLE')}; %#ok<AGROW>
    end
end
put_table(C, {'System', 'Inverters', 'Attack', '$|\Delta f|$ without (Hz)', ...
              '$|\Delta f|$ with (Hz)', 'Without module', 'With module'}, ...
          fullfile(out, 'table_attacks'), ...
          'Attack replays on the nonlinear model, D lowered; |Delta f| = largest deviation in the last 0.5 s');

% ---- baselines ----
C = {};
for c = 1:nC
    Dl = R(c).p5.layers.D;
    gc = R(c).p1.attack.gammaCritCoord;      % smallest destabilising rate found (coordinated)
    for k = 1:numel(Dl.budgets)
        b = Dl.budgets(k);
        [nm, cert] = budget_name(b.method, R(c).p4);
        C(end + 1, :) = {labels{c}, nm, sprintf('%.2f', max(b.gamma)), cert, ...
            sprintf('%.2f', max(b.gamma) / gc), yesno(b.destabilised, 'destabilised', 'stable')}; %#ok<AGROW>
    end
    C(end + 1, :) = {labels{c}, 'range check only', 'unlimited', 'no', '$\infty$', ...
        yesno(Dl.staticRangeCheck.destabilised, 'destabilised', 'stable')}; %#ok<AGROW>
    C(end + 1, :) = {labels{c}, 'per-inverter certificate', '--', ...
        yesno(Dl.decentralised.certificateExists, 'yes', 'does not exist'), '--', '--'}; %#ok<AGROW>
end
put_table(C, {'System', 'Rate budget', '$\gamma$ (s/s)', 'Certified', '$\gamma/\gamma_{crit}$', 'Attack search'}, ...
          fullfile(out, 'table_baselines'), ...
          'Proposed budget vs baselines; gamma_crit = smallest destabilising coordinated rate found (Phase 1)');

% ---- robustness ----
C = {};
for c = 1:nC
    S = R(c).p5.layers.C.scenarios;
    for k = 1:numel(S)
        rc = '--';
        if isfield(S, 'recertified')
            rc = yesno(S(k).recertified, 'yes', 'NO');
        end
        C(end + 1, :) = {labels{c}, S(k).scenario, sprintf('%.3f', S(k).frozenMaxRe), rc, ...
                         yesno(S(k).ok, 'ok', 'FAIL')}; %#ok<AGROW>
    end
    Ts = R(c).p5.layers.C.TcSweep;
    for k = 1:numel(Ts.Tc)
        C(end + 1, :) = {labels{c}, sprintf('$T_c$ = %.1f ms', 1e3 * Ts.Tc(k)), '--', '--', ...
            yesno(Ts.withinBound(k), 'within $\Delta t_{\max}$', 'above $\Delta t_{\max}$')}; %#ok<AGROW>
    end
end
put_table(C, {'System', 'Scenario', 'Frozen max Re (1/s)', 'Limits re-certified', 'Result'}, ...
          fullfile(out, 'table_robustness'), ...
          'Robustness of the deployed limits (box, rates, damping box) to line and load changes');

% ---- decentralisation test ----
C = cell(nC, 6);
for c = 1:nC
    d = R(c).p2.decentral;
    C(c, :) = {labels{c}, sprintf('%.1e', d.margin.subsystems), sprintf('%.1e', d.margin.inv_grid), ...
               sprintf('%.2f', d.margin.full), sprintf('%.1e', d.dual.s), yesno(d.proven, 'yes', 'no')};
end
put_table(C, {'System', 'One block per subsystem', 'Inverters + grid', 'Full storage', ...
              'Dual $s$', 'Non-existence proven'}, fullfile(out, 'table_decentral'), ...
          'Decentralisation test: best margin of block-diagonal storage (0 = no certificate)');

% ---- parameters (main case) ----
P = R(mc).p0.meta.P;
q = P.inv(1);
C = {
 'Rating, voltage, frequency', sprintf('%.0f kVA, %.0f V, %.0f Hz', P.base.Sb / 1e3, P.base.Vb, P.base.fb), '[P07]';
 'Inertia range $J = 2H$ (s), nominal', sprintf('%.1f--%.0f, %.0f', q.Jbox(1), q.Jbox(2), q.J0), '[14], [20]';
 'Damping $D$ (pu), range an attacker can write', sprintf('%.0f, %.1f--%.0f', q.D, q.Dbox(1), q.Dbox(2)), '[20], [14]';
 'Droop $K$ (pu); Q droop', sprintf('%.0f; %.4f', q.K, q.kq), '[20]; [P07]';
 'Washout corner $\omega_w$ (rad/s)', sprintf('%.0f', q.ww), 'this work';
 'LC filter $L_f$, $R_f$, $C_f$ (pu)', sprintf('%.4f, %.4f, %.3f', q.Lf, q.Rf, q.Cf), '[P07]';
 'Voltage PI $k_{pv}$, $k_{iv}$ (pu)', sprintf('%.3f, %.0f', q.kpv, q.kiv), '[P07]';
 'Current PI $k_{pc}$, $k_{ic}$ (pu)', sprintf('%.3f, %.0f', q.kpc, q.kic), '[P07]';
 'Current feed-forward; virtual resistance $R_v$ (pu)', sprintf('%.2f; %.4f', q.kffi, q.Rv), '[P07]; [14]';
 'Switching frequency; current limit', sprintf('%.0f kHz; %.1f pu', q.fsw / 1e3, q.Imax), '[14]';
 'Line $R$, $L$ (pu)', sprintf('%.4f, %.4f', P.lines(1).R, P.lines(1).L), '[14], [P07]';
 '$|\Delta f|$ limit; RoCoF limit', sprintf('%.1f Hz; %.0f Hz/s', P.gridCode.dfMax, P.gridCode.rocofMax), '[14]; this work';
 'Design load step', sprintf('%.1f pu', P.gridCode.dPmax), 'this work';
 'Legitimate rate $\gamma_{req}$', sprintf('%.1f s/s', P.gammaReq(1)), 'this work';
 'Control period $T_c$', sprintf('%.1f ms', 1e3 * R(mc).p5.dtBound.Tc), 'this work'};
put_table(C, {'Parameter', 'Value', 'Source'}, fullfile(out, 'table_params'), ...
          sprintf('Parameters of the %s system; [P07] = Pogaku et al. 2007', labels{mc}));

% ---- CIGRE feeder (if present) ----
k = find(strncmp(cases, 'cigre', 5), 1, 'last');
if ~isempty(k)
    P = R(k).p0.meta.P;
    C = {};
    for j = 1:numel(P.loads)
        b = P.loads(j).bus;
        nm = sprintf('%d', b);
        if isfield(P, 'busNames')
            nm = P.busNames{b};
        end
        S = hypot(P.loads(j).P, P.loads(j).Q) * P.base.Sb / 1e3;
        C(end + 1, :) = {nm, sprintf('%.0f', S), sprintf('%.3f', P.loads(j).P), ...
                         sprintf('%.3f', P.loads(j).Q)}; %#ok<AGROW>
    end
    put_table(C, {'Node', 'Load (kVA)', '$P$ (pu)', '$Q$ (pu)'}, fullfile(out, 'table_cigre'), ...
        sprintf('CIGRE LV residential feeder [46]: loads (pf 0.95), base %.0f kVA', P.base.Sb / 1e3));
end
end

function v = finite(x)
v = x(isfinite(x));
end

function m = total_time(r)
m = sum(arrayfun(@(k) r.(sprintf('p%d', k)).meta.elapsed_s, 0:5)) / 60;
end

function s = tgt(t)
s = strjoin(arrayfun(@(v) sprintf('%d', v), double(t), 'UniformOutput', false), ', ');
end

function [s, cert] = budget_name(m, p4)
switch m
    case 'allocation'
        s = 'proposed (allocation)';
        cert = yesno(p4.alloc.verified, 'yes', 'no');
    case 'equal split'
        s = 'largest certified, equal split';
        cert = yesno(p4.base.equalSplit.certified, 'yes', 'no');
    otherwise
        s = 'local rule [16]';
        cert = yesno(p4.base.kasisRule.certified, 'yes', 'no');
end
end

function put_table(C, head, base, caption)
fid = fopen([base '.csv'], 'w');
fprintf(fid, '%s\n', strjoin(cellfun(@csvq, head, 'UniformOutput', false), ','));
for k = 1:size(C, 1)
    fprintf(fid, '%s\n', strjoin(cellfun(@csvq, C(k, :), 'UniformOutput', false), ','));
end
fclose(fid);
fid = fopen([base '.tex'], 'w');
fprintf(fid, '%% %s\n%% generated by paper/make_figures.m\n', caption);
fprintf(fid, '\\begin{tabular}{l%s}\n\\toprule\n', repmat('c', 1, numel(head) - 1));
fprintf(fid, '%s \\\\\n\\midrule\n', strjoin(head, ' & '));
for k = 1:size(C, 1)
    fprintf(fid, '%s \\\\\n', strjoin(C(k, :), ' & '));
end
fprintf(fid, '\\bottomrule\n\\end{tabular}\n');
fclose(fid);
end

function s = csvq(x)
x = strrep(strrep(strrep(strrep(x, '$', ''), '\leq', '<='), '\infty', 'inf'), '\', '');
s = ['"' strrep(x, '"', '""') '"'];
end

function s = yesno(b, yes, no)
if b
    s = yes;
else
    s = no;
end
end
