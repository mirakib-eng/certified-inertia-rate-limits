function tests = test_pipeline
%TEST_PIPELINE  Tests of the pipeline machinery (not of the science).
%
%   Run from the GFM_RateCert folder (after main_run_all has set the path
%   once, or after addpath(genpath(pwd))):
%       results = runtests('test_pipeline')
%
%   Checks that the pipeline can never report success for work that was
%   not done: placeholders, failed or missing earlier phases, stale saved
%   results, and outputs that break their contract.

tests = functiontests(localfunctions);
end

% ---------------------------------------------------------------- fixtures
function setup(tc)
root = tempname;
mkdir(root);
opts = struct('caseName', '2inv', 'phases', 0:5, 'dryRun', false, ...
              'forceRerun', false, 'continueAfterFail', false, 'useSimulink', false);
tc.TestData.root = root;
tc.TestData.cfg  = default_settings(opts, root);
tc.TestData.P    = params_2inv();
end

function teardown(tc)
rmdir(tc.TestData.root, 's');
end

% ------------------------------------------------------------ gate status
function testPlaceholderIsNeverPass(tc)
verifyEqual(tc, gate_status(true, true, {}), 'NOT_EVALUATED');
verifyEqual(tc, gate_status(true, true, {'PASS', 'PASS'}), 'NOT_EVALUATED');
end

function testUpstreamFailureBlocksPass(tc)
verifyEqual(tc, gate_status(true, false, {'PASS', 'FAIL'}), 'NOT_EVALUATED');
verifyEqual(tc, gate_status(true, false, {'NOT_EVALUATED'}), 'NOT_EVALUATED');
end

function testRealPassAndFail(tc)
verifyEqual(tc, gate_status(true,  false, {'PASS'}), 'PASS');
verifyEqual(tc, gate_status(false, false, {'PASS'}), 'FAIL');
verifyEqual(tc, gate_status(true,  false, {}),       'PASS');
end

% ------------------------------------------------------- unwritten modules
function testNotImplementedStopsRealRun(tc)
verifyError(tc, @() not_implemented(tc.TestData.cfg, 'x', struct()), 'GFM:notImplemented');
end

function testDryRunPlaceholderIsMarked(tc)
cfg = tc.TestData.cfg;
cfg.dryRun = true;
out = not_implemented(cfg, 'x', struct('a', 1));
verifyTrue(tc, out.isPlaceholder);
verifyTrue(tc, any_placeholder(struct('inner', {{out}})));
end

% ------------------------------------------------------- saved-result reuse
function testPlaceholderNotReusedInRealRun(tc)
[cfg, P] = deal(tc.TestData.cfg, tc.TestData.P);
S = fake_phase(cfg, P, true, 'NOT_EVALUATED');
verifyFalse(tc, phase_is_current(cfg, P, S, cell(1, 0)));
end

function testChangedParametersMakeResultStale(tc)
[cfg, P] = deal(tc.TestData.cfg, tc.TestData.P);
S = fake_phase(cfg, P, false, 'PASS');
verifyTrue(tc, phase_is_current(cfg, P, S, cell(1, 0)));
P2 = P;
P2.inv(1).D = P2.inv(1).D + 1;
verifyFalse(tc, phase_is_current(cfg, P2, S, cell(1, 0)));
end

function testChangedSettingsMakeResultStale(tc)
[cfg, P] = deal(tc.TestData.cfg, tc.TestData.P);
S = fake_phase(cfg, P, false, 'PASS');
cfg2 = cfg;
cfg2.solver.tolFinal = 1e-9;
verifyFalse(tc, phase_is_current(cfg2, P, S, cell(1, 0)));
end

function testChangedUpstreamMakesResultStale(tc)
[cfg, P] = deal(tc.TestData.cfg, tc.TestData.P);
S = fake_phase(cfg, P, false, 'PASS', {'run-A'});
verifyTrue(tc,  phase_is_current(cfg, P, S, {'run-A'}));
verifyFalse(tc, phase_is_current(cfg, P, S, {'run-B'}));
end

% -------------------------------------------------- phase dependencies
function testMissingUpstreamStops(tc)
[cfg, P] = deal(tc.TestData.cfg, tc.TestData.P);
verifyError(tc, @() require_phases(cfg, P, struct(), 2), 'GFM:missingPhase');
end

function testFailedUpstreamStops(tc)
[cfg, P] = deal(tc.TestData.cfg, tc.TestData.P);
R.phase0 = fake_phase(cfg, P, false, 'FAIL');
verifyError(tc, @() require_phases(cfg, P, R, 1), 'GFM:upstreamFailed');
end

function testNotEvaluatedUpstreamStopsRealRun(tc)
[cfg, P] = deal(tc.TestData.cfg, tc.TestData.P);
R.phase0 = fake_phase(cfg, P, false, 'NOT_EVALUATED');
verifyError(tc, @() require_phases(cfg, P, R, 1), 'GFM:upstreamNotEvaluated');
end

function testStaleSavedUpstreamStops(tc)
[cfg, P] = deal(tc.TestData.cfg, tc.TestData.P);
S = fake_phase(cfg, P, false, 'PASS');
save_phase(cfg, 0, S);
P2 = P;
P2.gammaReq = 2 * P.gammaReq;
verifyError(tc, @() require_phases(cfg, P2, struct(), 1), 'GFM:stalePhase');
end

function testCurrentSavedUpstreamIsLoaded(tc)
[cfg, P] = deal(tc.TestData.cfg, tc.TestData.P);
S = fake_phase(cfg, P, false, 'PASS');
save_phase(cfg, 0, S);
R = require_phases(cfg, P, struct(), 1);
verifyEqual(tc, R.phase0.meta.runId, S.meta.runId);
end

% ------------------------------------------------------------ contracts
function testContractDetectsMissingFields(tc)
S.box.Jbox = [1 10];
S.local = {struct('verified', true), struct('gammaCert', 1)};
missing = check_contract(S, {'box.Jbox', 'box.certified', 'local{}.verified'});
verifyEqual(tc, sort(missing), sort({'box.certified', 'local{}.verified'}));
end

function testModelPhaseSatisfiesContract(tc)
% Phase 0 output carries every field its contract requires.
cfg = tc.TestData.cfg;
cfg.quiet = true;
P = tc.TestData.P;
C = phase_contracts();
S = run_phase0_model(cfg, P, struct());
verifyEmpty(tc, check_contract(S, C{1}));
verifyFalse(tc, any_placeholder(S));
end

% --------------------------------------------------------------- helper
function S = fake_phase(cfg, P, isPlaceholder, status, upstream)
if nargin < 5
    upstream = cell(1, 0);
end
S.isPlaceholder = isPlaceholder;
S.meta = run_meta(cfg, P, upstream, 0);
S.gate = struct('status', status, 'reason', '', 'msg', '');
end
