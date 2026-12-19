function patch_tradeoff_dtmax(caseName)
%PATCH_TRADEOFF_DTMAX  Re-evaluate the dtMax column of the Phase-2 budget
%   trade-off with the current Corollary 2 bound (phase5/dt_max_bound.m).
%
%   patch_tradeoff_dtmax('cigreLV4')
%
%   Why: on 28-Nov-2026 Corollary 2 was tightened (midpoint interpolant,
%   dtMax = 4 alpha / sum(...), twice the earlier bound) while the cigreLV4
%   final run was already past Phase 2. Its trade-off row for budget t = 1
%   still holds the old value (67.6 us, 'not enough'). The deployed
%   certificate is the same either way: with the new bound t = 1 is accepted
%   and t = 2 halves dtMax again (about 68 us < Tc), so t = 1 stays deployed.
%   This function only recomputes column 4 (dtMax) for the deployed budget
%   and marks the row ok; nothing else in phase2.mat changes (meta and
%   gate are kept, so Phases 3-5 stay current).

root = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root, 'config'), fullfile(root, 'utils'), fullfile(root, 'phase2'), ...
        fullfile(root, 'phase5'), fullfile(root, 'model'));
opts = struct('caseName', caseName, 'phases', 0:5, 'dryRun', false, 'forceRerun', false, ...
              'continueAfterFail', false, 'useSimulink', false);
cfg = default_settings(opts, root);
P   = feval(['params_' caseName]);
f0  = fullfile(cfg.resultsDir, 'phase0.mat');
f2  = fullfile(cfg.resultsDir, 'phase2.mat');
L0  = load(f0, 'S');
L1  = load(fullfile(cfg.resultsDir, 'phase1.mat'), 'S');
L2  = load(f2, 'S');
S   = L2.S;
c   = S.certDeploy;
lim = struct('cert', c, 'gamma', c.gamma, 'Jbox', L1.S.box.Jbox, 'delta', c.delta, 'lamUp', c.lamUp);
b   = dt_max_bound(cfg, P, L0.S, lim);
row = find(S.tradeoff(:, 1) == c.t, 1);
fprintf('%s: budget t = %g, dtMax old %.3g s -> new %.3g s (Tc %.3g s)\n', caseName, c.t, ...
        S.tradeoff(row, 4), b.dtMax, cfg.screen.Tc);
S.tradeoff(row, 4) = b.dtMax;
S.tradeoffNote = sprintf(['dtMax of budget t = %g re-evaluated on %s with the midpoint form of ' ...
    'Corollary 2 (tools/patch_tradeoff_dtmax.m); larger budgets not re-run (dtMax ~ 1/t < Tc).'], ...
    c.t, char(datetime('now')));
copyfile(f2, [f2(1:end-4) '_before_patch.mat']);
save(f2, 'S');
fprintf('saved %s (backup *_before_patch.mat)\n', f2);
end
