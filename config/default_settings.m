function cfg = default_settings(opts, root)
%DEFAULT_SETTINGS  Numerical settings shared by all test cases.
%
%   cfg = default_settings(opts, root)
%
%   Physical data (inverters, lines, loads, limits) are in params_<case>.m.
%   Everything here is a numerical setting: solver, SOS degrees, attack
%   search (Table 5), robustness sweeps (Table 7) and gate tolerances.
%   Changing any value in settings_signature.m makes saved results stale.

cfg = opts;
cfg.root       = root;
cfg.resultsDir = fullfile(root, 'results', opts.caseName);
cfg.logDir     = fullfile(cfg.resultsDir, 'logs');
if ~exist(cfg.logDir, 'dir')
    mkdir(cfg.logDir);
end

% ---- Optimisation (Section 8.12) ----
cfg.solver.name       = 'mosek';
cfg.solver.final      = false;   % true = tight tolerances for final certificates
cfg.solver.tolFinal   = 1e-8;    % MOSEK tolerance for final certificates
cfg.solver.verbose    = 0;

% ---- SOS / LMI (Sections 8.4-8.7) ----
cfg.sos.degP        = 1;      % P_i(c) affine first
cfg.sos.degMult     = 2;      % degree of the SOS multipliers
cfg.sos.nUnseen     = 2000;   % unseen points for the a-posteriori eig check
cfg.sos.gammaBisect = [0 200 0.01];  % [low high relTol] for |dJ/dt| bisection [s/s]
cfg.sos.maxShrink   = 3;      % times the frozen box may shrink toward J0
cfg.sos.maxInvSOS  = 2;      % more inverters: gridded certificate at zero rate instead of SOS
cfg.sos.levelWeight = 1e-3;   % (legacy decentralised design, see legacy/)
cfg.sos.passivityDiagnostic = true;   % (legacy decentralised design, see legacy/; unused)
cfg.sos.stage1Perf  = true;   % design P_i with the level constraint and (6)
                              % in phase 2 (Stage 1, Sec. 8.7), not afterwards

% ---- Phase 1: eigenvalue scan and Floquet map (Sec. 8.4) ----
cfg.scan.nGrid         = 41;          % grid points per parameter (exploration only)
cfg.scan.maxPoints = 3000;   % eig scan points for 3 or more inverters (grid per J = maxPoints^(1/nInv))
cfg.floquet.nFreq      = 60;
cfg.floquet.nAmp       = 20;
cfg.floquet.freqRangeHz = [0.1 30];   % must cover twice the modal frequencies

% ---- Phase 1: attack search (Table 5) ----
cfg.attack.tamperD  = true;  % attacker also writes D in P.inv(i).Dbox (as in [14]); D may switch arbitrarily
cfg.attack.horizons   = [2 5 10];     % T_a [s]
cfg.attack.seeds      = 1:20;         % 20 fixed seeds per scenario
cfg.attack.maxIter    = 500;          % per run (Table 5; final paper run)
cfg.attack.relTol     = 1e-4;
cfg.attack.families   = {'periodic', 'piecewise', 'optimised'};
cfg.attack.nSegments  = 8;            % N_s segments per period (piecewise families)
cfg.attack.knowledge  = {'white', 'grey'};
cfg.attack.nSub       = 32;           % sub-steps per period (periodic, triangle)
cfg.attack.cmaesEvals = 1500;         % CMA-ES evaluation budget per run
cfg.attack.nFreqCrit  = 40;           % frequencies scanned for gamma_crit
cfg.attack.useParallel = true;        % parfor over runs if Parallel Toolbox exists

% ---- LMI settings (Phases 1-4) ----
cfg.lmi.eps      = 1e-6;     % strictness margin of frozen certificates
cfg.lmi.deltaMin = 1e-6;     % smallest state margin delta_i (scaled coordinates)
cfg.lmi.epsP     = 1e-6;     % P(J) >= epsP*I

% ---- Phase 3: region Omega and Theorem 3 ----
cfg.region.r       = 0.2;    % radius of the ball for the Taylor bound L_g [pu] (Euclidean estimate)
cfg.region.nSample = 400;    % samples for L_g
cfg.region.nLevel  = 2000;   % samples per level when searching the level set {V <= c}
cfg.region.nBisect = 30;     % bisection steps on log(c)
cfg.perf.nGrid     = 21;     % grid per J for the RoCoF gain (then refined)
cfg.perf.nUnseen   = 500;    % unseen points for the a-posteriori check
cfg.perf.rocofMode = 'auto';  % RoCoF LMIs in perf_storage: 'grid' | 'corners' | 'none' | 'auto' (corners for 4+ inverters)
cfg.perf.rocofWeights = [1 0.2 0.05];  % RoCoF weights tried in the storage objective (t = 1)
cfg.perf.alphaFrac = [0.5 0.25 0.1 0.03];
cfg.perf.backoff   = 1.05;     % retry: nu <= 1.05 x optimum, margin maximised (strictly feasible storage)  % decay rates tried, x slowest frozen decay (phase 1)

% ---- Phase 2/4: centralised network certificate ----
cfg.central.nGridMany = 4;   % grid points per J for 3+ inverters (log-spaced, cert_grid)
cfg.central.nGrid   = 5;     % grid points per J (gridded LPV certificate; x damping corners)
cfg.central.nUnseen = 1000;  % unseen points for the a-posteriori check
cfg.central.tMax    = 50;    % upper end of the bisection [s/s, largest gamma]
cfg.central.relTol  = 0.02;  % relative tolerance of the bisection
cfg.central.PkStructure = 'auto'; % 'full' | 'block' (P_i on inverter i only) | 'auto' (block if >= 3 inverters)
cfg.central.rateSlack   = 'auto'; % true: one LMI with slack Q_i >= +-P_i instead of 2^n rate corners
cfg.central.dampingSproc = 'auto'; % true: one LMI for all damping values (S-procedure) instead of 2^n corners; auto = 4+ inverters
cfg.central.nGridLarge  = 3;    % grid points per J (log-spaced) for 4 or more inverters
cfg.central.condMax = 1e4;   % I <= P(J) <= condMax*I when the margin is maximised
cfg.central.marginFrac = 0.5; % keep this share of the largest margin (slack between grid points)
cfg.decentral.tol   = 1e-6;  % margin above which a block-diagonal certificate "exists"
cfg.netcheck.nUnseen = 3000; % Phase 3 independent re-check (fresh seed)
cfg.alloc.backoff   = 0.8;   % largest deployed budget tried = backoff * certified budget
cfg.alloc.fullTradeoff = false; % true: evaluate every budget of the trade-off (Fig. R14)

% ---- Phase 5: screening module and validation ----
cfg.screen.Tc      = 1e-4;   % module period [s]: runs at the 10 kHz control/PWM rate of [14]
if ~isempty(getenv('GFM_TC'))     % review 2026-12: module period override (rev_6inv.m)
    cfg.screen.Tc = str2double(getenv('GFM_TC'));
end
cfg.screen.tauMax  = 0.5;    % stale-command limit [s]
cfg.layers.Tsim    = 4;      % attack simulations [s]
cfg.layers.tStep   = 1;      % load step time [s] (layer B)
cfg.layers.nLemma1 = 2000;   % random command streams (layer A)
cfg.layers.growthLimit = 10; % deviation growth that counts as unstable
cfg.layers.TsimAttack  = 15; % attack replays (layer B) [s]: slow growth needs time to show
cfg.layers.maxStepAttack = 1e-3; % max ODE step in the attack replays [s]
cfg.layers.recertify = true;   % layer C: certify the deployed limits again for every
                               % perturbed network (lines x0.7/x1.3, load x0.5/x1.5)

% ---- Simulink EMT model (phase 0 cross-check, phase 5 validation) ----
cfg.emt.Tsim     = 6;        % simulated time [s]
cfg.emt.Tavg     = 0.5;      % averaging window at the end [s]
cfg.emt.maxStep  = 2e-5;     % solver max step [s]
cfg.emt.relTol   = 1e-4;

% ---- Phase 5: robustness sweeps (Table 7, layer C) ----
cfg.robust.lineScale   = [0.7 1.3];   % line R, L +-30 %
cfg.robust.loadScale   = [0.5 1.5];   % load +-50 %
cfg.robust.delay       = [0 0.5];     % command delay [s]
cfg.robust.Tc          = [];          % control periods to sweep [s], set later
cfg.robust.nMonteCarlo = 100;

% ---- Tolerances used by the gate checks ----
cfg.check.tolModel = 1e-8;   % Proposition 1: change of equilibrium with c
cfg.check.tolEig   = 1e-6;   % hand-built model vs linearize()
cfg.check.tolGap   = 1e-6;   % Proposition 3: t_alloc <= t_central
cfg.check.tolLMI   = 1e-8;   % independent check of the coupling LMI (4)
cfg.check.tolSolve = 1e-7;   % allowed primal residual in check_solve
cfg.check.tolEq    = 1e-8;   % largest |f(x*)| accepted as an equilibrium
cfg.check.nProp1   = 5;      % random (J, D) points for the Proposition 1 check
cfg.check.tolLin   = 1e-6;   % affine-in-1/J and port-decomposition checks
cfg.check.tolEMT   = 5e-3;   % EMT vs model steady state [pu, Hz, rad]

% ---- Names and Table 14 advice ----
cfg.phaseNames = { ...
    'Model building (WP1)', ...
    'Frozen-stable box and threat (O1)', ...
    'Centralised J-certificate + decentralisation test (O2)', ...
    'Network check, region and grid-code certificate (O3, O6)', ...
    'Rate-budget allocation (O4)', ...
    'Screening module and EMT validation (O5)'};
cfg.gateNames = {'Model check', 'Gate G1', 'Gate G2', 'Gate G3', 'Gate G4', ...
                 'Success criteria'};
% (Gate results are PASS, FAIL or NOT_EVALUATED; see gate_status.m.)
cfg.gateAdvice = { ...
    'Fix the model first: check Proposition 1 and compare with linearize() of the averaged Simulink model.', ...
    'Extend the threat model (coordinated attacks, set-points); otherwise report the negative result, which is itself publishable.', ...
    'Shrink the J box, raise D or lower gammaReq; try a richer P(J) (e.g. quadratic in J); report the trade-off.', ...
    'Refine the grid (cfg.central.nGrid) or shrink the box; check the saturation radius rSat.', ...
    'Lower cfg.alloc.backoff only if gammaReq is still met; report the largest certifiable dPmax.', ...
    'Report every failing case with its cause (model mismatch, saturation, discretisation).'};
end
