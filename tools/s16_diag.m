function s16_diag(caseName)
%S16_DIAG  Why does the frozen-box certificate fail for the 6-inverter case?
%   One central_rate_cert('fixed', 0) solve on the Phase-1 box with the
%   solver output on, then the solve report (code, text, time, residual).
if nargin < 1
    caseName = 'cigreLV6';
end
root = fileparts(fileparts(mfilename('fullpath')));
sub = {'config', 'model', 'pipeline', 'phase1', 'phase2', 'phase3', 'phase4', 'phase5', 'utils', 'tools'};
for s = 1:numel(sub)
    addpath(fullfile(root, sub{s}));
end
co  = struct('caseName', caseName, 'phases', 0:5, 'dryRun', false, 'forceRerun', false, ...
             'continueAfterFail', false, 'useSimulink', false);
cfg = default_settings(co, root);
cfg.solver.verbose = 1;
P   = feval(['params_' caseName]);
diary(fullfile(root, 'results', ['s16_diag_' caseName '.txt']));
cl = onCleanup(@() diary('off'));
M = load_phase(cfg, 0);
Jb = repmat([0.2 8], P.nInv, 1);
t0 = tic;
c = central_rate_cert(cfg, P, M, Jb, 'fixed', zeros(1, P.nInv));
fprintf('\nS16_DIAG: %.0f s total\n', toc(t0));
disp(c.solveInfo);
fprintf('delta %g, verified %d, worstCheck %g\n', c.delta, c.verified, c.worstCheck);
end
