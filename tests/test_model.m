function tests = test_model
%TEST_MODEL  Tests of the Step 1 model (phase 0).
%
%   Run from the GFM_RateCert folder, after addpath(genpath(pwd)):
%       results = runtests('test_model')
%
%   The reference numbers below were computed by an independent Python
%   (numpy/scipy) implementation of the same equations, for the EXAMPLE
%   values in params_2inv.m. They catch transcription errors in the
%   MATLAB code. Once you replace the example values with your Table R3
%   values, the two reference tests will fail; that is expected, and the
%   other tests still apply.

tests = functiontests(localfunctions);
end

% ---------------------------------------------------------------- fixtures
function setupOnce(tc)
root = tempname;
mkdir(root);
opts = struct('caseName', '2inv', 'phases', 0, 'dryRun', false, ...
              'forceRerun', false, 'continueAfterFail', false, 'useSimulink', false);
cfg = default_settings(opts, root);
P   = params_2inv_example();
eq  = equilibrium(cfg, P);
net = build_network(cfg, P, eq);
tc.TestData.root = root;
tc.TestData.cfg  = cfg;
tc.TestData.P    = P;
tc.TestData.eq   = eq;
tc.TestData.net  = net;
end

function teardownOnce(tc)
rmdir(tc.TestData.root, 's');
end

% ------------------------------------------------- against the reference
function testEquilibriumMatchesReference(tc)
eq  = tc.TestData.eq;
ref = reference();
verifyEqual(tc, eq.omegaStar,        ref.omegaStar, 'AbsTol', 1e-8);
verifyEqual(tc, eq.summary.invP,     ref.invP,      'AbsTol', 1e-7);
verifyEqual(tc, eq.summary.invQ,     ref.invQ,      'AbsTol', 1e-7);
verifyEqual(tc, eq.summary.invV,     ref.invV,      'AbsTol', 1e-7);
verifyEqual(tc, eq.summary.invDelta, ref.invDelta,  'AbsTol', 1e-7);
end

function testEigenvaluesMatchReference(tc)
ref = reference();
lam = tc.TestData.net.eigNominal;
lamRef = complex(ref.eigRe, ref.eigIm);
verifyEqual(tc, numel(lam), numel(lamRef), 'number of states');
worst = 0;
for k = 1:numel(lamRef)
    d = min(abs(lam - lamRef(k))) / max(1, abs(lamRef(k)));
    worst = max(worst, d);
end
verifyLessThan(tc, worst, 1e-4, 'largest relative eigenvalue mismatch');
end

% ------------------------------------------------- structural properties
function testProposition1(tc)
verifyLessThan(tc, tc.TestData.eq.prop1Error, tc.TestData.cfg.check.tolModel);
end

function testAffineInInverseJ(tc)
net = tc.TestData.net;
verifyLessThan(tc, net.affineError, tc.TestData.cfg.check.tolLin);
verifyLessThan(tc, net.qRowError,   tc.TestData.cfg.check.tolLin);
end

function testPortDecompositionReproducesNetwork(tc)
verifyLessThan(tc, tc.TestData.net.decompError, tc.TestData.cfg.check.tolLin);
end

function testInterconnectionShapes(tc)
net = tc.TestData.net;
lay = net.lay;
verifySize(tc, net.T, [lay.nu + lay.ny, lay.nu + lay.ny]);
verifySize(tc, net.N, [lay.nu + lay.ny, lay.ny]);
verifyEqual(tc, sort(sum(net.T, 1)), ones(1, lay.nu + lay.ny));   % T is a permutation
end

function testNoZeroEigenvalue(tc)
% The common frame rotates with inverter 1, so there is no common-angle mode.
verifyGreaterThan(tc, min(abs(tc.TestData.net.eigNominal)), 1e-3);
end

function testSteadyStateFrequencyFollowsDroop(tc)
% Power balance: sum K_i (omega* - 1) = sum Pref_i - P_delivered
P  = tc.TestData.P;
eq = tc.TestData.eq;
K  = sum([P.inv.K]);
dP = sum([P.inv.Pref]) - sum(eq.summary.invP);
verifyEqual(tc, eq.omegaStar - 1, dP / K, 'AbsTol', 1e-9);
end

function testLoadStepDirection(tc)
% A load increase lowers the frequency: omega rows of Ed are positive
% (xi(0) = x_old - x_new = Ed*dP, and x_new has the lower frequency).
eq  = tc.TestData.eq;
lay = tc.TestData.net.lay;
verifyGreaterThan(tc, eq.Ed(lay.iOmega), 0);
end

% ----------------------------------------------------------- reference
function ref = reference()
% Python reference (tools/ref_model.py) for the example params_2inv values.
ref.omegaStar = 1.0010714712735496;
ref.invP      = [0.4785705745290106 0.27857057452901063];
ref.invQ      = [0.10804706868853825 0.12940057659934934];
ref.invV      = [0.994597646565573 0.9935299711700325];
ref.invDelta  = [0.0 -0.031922423053963624];
ref.eigRe = [-1.4758378212290586 -2.010376936519675 -2.8490814427844775 -2.8490814427844775 ...
    -5.238963749211159 -5.238963749211159 -6.770002837889446 -11.259607517028549 ...
    -11.259607517028549 -11.259619641568753 -11.259619641568753 -30.921939867749884 ...
    -30.921939867749884 -31.788128217025086 -41.94288796428668 -716.2709915444586 ...
    -716.2709915444586 -729.6567543821352 -729.6567543821352 -1166.9255085974091 ...
    -1166.9255085974091 -2210.28369238779 -2210.28369238779 -2463.406529368232 ...
    -2463.406529368232 -2558.5614668805456 -2558.5614668805456 -2914.5629977222097 ...
    -2914.5629977222097 -2950.383955888984 -2950.383955888984 -6550.4458167533885 ...
    -6550.4458167533885];
ref.eigIm = [0.0 0.0 -21.98616800781038 21.98616800781038 302.6880959840716 ...
    -302.6880959840716 0.0 3.783708673625208e-05 -3.783708673625208e-05 ...
    7.364902605486404e-06 -7.364902605486404e-06 -314.43003935543163 314.43003935543163 ...
    0.0 0.0 1284.4341173503929 -1284.4341173503929 -1221.9039805846044 1221.9039805846044 ...
    -482.7395774744644 482.7395774744644 460.175666372292 -460.175666372292 ...
    -7915.828644527971 7915.828644527971 -8892.831632966745 8892.831632966745 ...
    -8187.770186361548 8187.770186361548 9157.820146149068 -9157.820146149068 ...
    -350.52643412078015 350.52643412078015];
end
