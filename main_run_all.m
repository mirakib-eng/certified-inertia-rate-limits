%% MAIN_RUN_ALL  Execution pipeline for the GFM rate-certificate project.
%
%  Project: Preventing Instability From Parameter-Tampering Attacks in
%  Grid-Forming Microgrids via Certified Inertia Rate Limits.
%
%  HOW TO USE
%    1. Edit the OPTIONS block below.
%    2. Run this script (from any folder).
%    3. Each phase saves results/<case>/phaseN.mat (with its gate result),
%       and every run writes a log to results/<case>/logs/.
%
%  GATE RESULTS (Table 14)
%    PASS           the phase was really computed and its gate holds
%    FAIL           the phase was really computed and its gate does not hold
%    NOT_EVALUATED  placeholder data, or an earlier phase did not pass.
%                   This is never a success.
%
%  DRY RUN (opts.dryRun = true, off by default)
%    Only for testing the pipeline itself before the science code exists:
%    unwritten modules return placeholder data, and every gate is
%    NOT_EVALUATED. Never use dry-run output for anything else.
%
%  SAFETY RULES
%    - A phase cannot use an earlier phase that failed its gate, is
%      missing, is out of date, or is placeholder data (unless
%      opts.continueAfterFail = true, for diagnosis only; the later
%      phases are then marked NOT_EVALUATED).
%    - Every phase output is checked against its contract
%      (config/phase_contracts.m) before it is saved.
%    - A saved phase is re-used only if the parameters, the settings and
%      all earlier phases are unchanged.
%
%  PHASES (Sections 8.4-8.8)
%    0  Model building (WP1)                        -> model check (Prop. 1)
%    1  Frozen-stable box and threat (O1)           -> Gate G1
%    2  Local J-certificate (O2a)                   -> Gate G2
%    3  Network theorem, region, Theorem 3 (O3, O6) -> Gate G3
%    4  Rate-budget allocation (O4)                 -> Gate G4
%    5  Screening module and EMT validation (O5)    -> success criteria (9.4)
%
%  TESTS OF THE PIPELINE ITSELF:  runtests('test_pipeline')

clear; clc;

%% ======================== OPTIONS (edit here) ===========================
opts.caseName          = '2inv';   % '2inv', 'cigreLV' (3 inverters) or 'cigreLV4' (4 inverters, slow)
opts.phases            = 0:5;      % phases to run, e.g. 0, 0:1, or 3 alone
opts.dryRun            = false;    % true = pipeline test with placeholders only
opts.forceRerun        = false;    % true = ignore saved results
opts.continueAfterFail = false;    % true = run later phases after a FAIL (diagnosis only)
opts.useSimulink       = false;    % Simulink cross-check (phase 0) and EMT (phase 5)
%% ========================================================================

% run_all_cases sets the case through the environment variable GFM_CASE
if ~isempty(getenv('GFM_CASE'))
    opts.caseName = getenv('GFM_CASE');
end
% GFM_PHASES (e.g. '2:5') recomputes only those phases, ignoring their saved results
if ~isempty(getenv('GFM_PHASES'))
    opts.phases = str2num(getenv('GFM_PHASES')); %#ok<ST2NM>
    opts.forceRerun = true;
end

% ---- Paths ----
root = fileparts(mfilename('fullpath'));
subfolders = {'config', 'model', 'pipeline', 'phase1', 'phase2', 'phase3', ...
              'phase4', 'phase5', 'simulink', 'tests', 'utils', 'ext', 'paper'};
addpath(root);
for s = 1:numel(subfolders)
    addpath(fullfile(root, subfolders{s}));
end
cleanup_old_files(root);           % after an update extracted over an older copy

% ---- Settings, parameters and log ----
opts.phases = unique(opts.phases(:)');
assert(all(ismember(opts.phases, 0:5)), 'opts.phases must be within 0:5.');
cfg = default_settings(opts, root);
P   = feval(['params_' cfg.caseName]);

logFile = fullfile(cfg.logDir, ['run_' char(datetime('now', 'Format', 'yyyyMMdd_HHmmss')) '.txt']);
diary(logFile);
log_msg(cfg, 'GFM rate-certificate pipeline | case: %s | phases: %s', ...
        cfg.caseName, mat2str(cfg.phases));
if cfg.dryRun
    log_msg(cfg, ['*** DRY RUN: placeholder data. Every gate will be NOT_EVALUATED. ' ...
                  'Nothing from this run is a result. ***']);
end
cfg.env = check_environment(cfg);
validate_params(cfg, P);
set_plot_style();

% ---- Pipeline definition: one runner, one gate and one contract per phase ----
runners   = {@run_phase0_model, @run_phase1_threat, @run_phase2_local, ...
             @run_phase3_network, @run_phase4_allocation, @run_phase5_validation};
gates     = {@gate_G0_model, @gate_G1, @gate_G2, @gate_G3, @gate_G4, @check_success};
contracts = phase_contracts();

% ---- Run ----
R = struct();                 % all phase results: R.phase0 ... R.phase5
recompute = cfg.forceRerun;   % once a phase is recomputed, later ones are too
report = cell(0, 4);          % phase, how, status, reason
try
    for k = cfg.phases
        tag = sprintf('phase%d', k);
        log_msg(cfg, '\n=== Phase %d: %s ===', k, cfg.phaseNames{k+1});

        % Earlier phases must exist, be current, and have passed
        R = require_phases(cfg, P, R, k);
        upstream = upstream_ids(R, k);

        % Re-use the saved result if it is still current
        S = [];
        if ~recompute && exist(phase_file(cfg, k), 'file')
            S = load_phase(cfg, k);
            if ~phase_is_current(cfg, P, S, upstream, k) || ...
                    ~isempty(check_contract(S, contracts{k+1})) || ...   % saved by older code
                    (isfield(S, 'gate') && strcmp(S.gate.status, 'FAIL'))   % failed: try again
                S = [];
            end
        end

        % Otherwise compute it and check its contract
        computed = isempty(S);
        if computed
            t0 = tic;
            S = runners{k+1}(cfg, P, R);
            missing = check_contract(S, contracts{k+1});
            if ~isempty(missing)
                error('GFM:contract', ['Phase %d output is missing: %s. ' ...
                      'See the help text of the module that should set it.'], ...
                      k, strjoin(missing, ', '));
            end
            S.isPlaceholder = any_placeholder(S);
            S.meta = run_meta(cfg, P, upstream, toc(t0));
            recompute = true;
            how = sprintf('computed in %.1f s', S.meta.elapsed_s);
        else
            how = 'loaded from disk';
        end
        R.(tag) = S;

        % Gate: PASS / FAIL / NOT_EVALUATED
        [pass, msg] = gates{k+1}(cfg, P, R);
        [status, reason] = gate_status(pass, S.isPlaceholder, upstream_status(R, k));
        newGate = struct('status', status, 'reason', reason, 'msg', msg);
        if computed || ~isfield(S, 'gate') || ~isequal(S.gate, newGate)
            S.gate = newGate;
            R.(tag) = S;
            save_phase(cfg, k, S);    % saved together with its gate result
        end

        log_msg(cfg, 'Phase %d %s.', k, how);
        gateName = cfg.gateNames{k+1};
        switch status
            case 'PASS'
                log_msg(cfg, '%s: PASS - %s', gateName, msg);
            case 'FAIL'
                log_msg(cfg, '%s: FAIL - %s', gateName, msg);
                log_msg(cfg, 'What to do (Table 14): %s', cfg.gateAdvice{k+1});
            otherwise
                log_msg(cfg, '%s: NOT EVALUATED - %s', gateName, reason);
                if ~S.isPlaceholder
                    log_msg(cfg, '   diagnosis only: %s', msg);
                end
        end
        report(end+1, :) = {k, how, status, reason}; %#ok<SAGROW>

        if strcmp(status, 'FAIL') && ~cfg.continueAfterFail
            log_msg(cfg, ['Stopped: later phases must not use a result that failed its gate. ' ...
                          'Set opts.continueAfterFail = true to run them for diagnosis only.']);
            break
        end
    end
catch ME
    diary off
    rethrow(ME)
end

% ---- Summary and overall verdict ----
log_msg(cfg, '\n=== Summary ===');
log_msg(cfg, '%-6s %-22s %-14s %s', 'Phase', 'How', 'Gate', 'Reason');
for r = 1:size(report, 1)
    log_msg(cfg, '%-6d %-22s %-14s %s', report{r, 1}, report{r, 2}, report{r, 3}, report{r, 4});
end
st = report(:, 3)';
if any(strcmp(st, 'FAIL'))
    overall = 'FAIL';
elseif isempty(st) || any(strcmp(st, 'NOT_EVALUATED'))
    overall = 'NOT EVALUATED - this run produced no scientific result';
elseif size(report, 1) == 6
    overall = 'PASS - all six phases computed and passed';
else
    overall = sprintf('PASS so far - only phases %s were run', mat2str([report{:, 1}]));
end
log_msg(cfg, '\nOVERALL: %s', overall);
log_msg(cfg, 'Results: %s', cfg.resultsDir);
log_msg(cfg, 'Log:     %s', logFile);
diary off
