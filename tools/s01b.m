function O = s01b(caseName)
%S01B  Review S01, second step: a continuous-domain certificate of the
%   deployed limits whose Corollary-2 constant N_i is small enough that
%   dtMax >= 1.1 Tc. The first S01 run maximised the margin only, and its
%   storage had N_i 3-7 times larger than the gridded one (dtMax < Tc).
%   Here N_i <= Nbar_i is imposed on the whole box (cont_rate_cert .Nbar),
%   Nbar_i = 4 alpha / (1.1 Tc sum_k gamma_k / Jmin_k^2), for alpha = 1, 0.75,
%   0.5, 0.25 x the deployed alpha (first feasible kept).
%   OUTPUT results/<case>/s01b.mat, log results/s01b_log_<case>.txt
root = fileparts(fileparts(mfilename('fullpath')));
sub = {'config', 'model', 'pipeline', 'phase1', 'phase2', 'phase3', 'phase4', 'phase5', 'utils', 'tools'};
for s = 1:numel(sub)
    addpath(fullfile(root, sub{s}));
end
if exist('sdpsettings', 'file') ~= 2
    f = dir(fullfile(root, '**', 'sdpsettings.m'));
    if ~isempty(f)
        p = genpath(fileparts(f(1).folder));
        parts = strsplit(p, pathsep);
        addpath(strjoin(parts(~contains(parts, [filesep '.git'])), pathsep));
    end
end
co  = struct('caseName', caseName, 'phases', 0:5, 'dryRun', false, 'forceRerun', false, ...
             'continueAfterFail', false, 'useSimulink', false);
cfg = default_settings(co, root);
cfg.quiet = true;
P   = feval(['params_' caseName]);
diary(fullfile(root, 'results', ['s01b_log_' caseName '.txt']));
cl = onCleanup(@() diary('off'));
M   = load_phase(cfg, 0);
S5  = load_phase(cfg, 5);
Jb  = S5.limits.Jbox;
gam = S5.limits.gamma(:)';
aDep = S5.limits.cert.alpha;
Tc  = cfg.screen.Tc;
K   = sum(gam ./ Jb(:, 1)' .^ 2);
fprintf('\n=== S01b continuous certificate with dtMax >= 1.1 Tc: %s ===\n', caseName);
O = struct('caseName', caseName, 'feasible', false, 'alpha', NaN, 'Nbar', NaN, 'cert', []);
for fa = [1 0.75 0.5 0.25]
    a = fa * aDep;
    Nb = 4 * a / (1.1 * Tc * K) * ones(1, P.nInv);
    c = cont_rate_cert(cfg, P, {M.net}, Jb, gam, a, struct('Nbar', Nb));
    fprintf('   alpha %.4f, Nbar %.1f: %s (%.0f s)', a, Nb(1), yn(c.solveInfo.ok), c.solveInfo.time_s);
    if c.solveInfo.ok
        fprintf(' -> rigorous N %s, dtMax %.1f us, code test %.1e, verified %d\n', mat2str(c.Nrig, 4), ...
                1e6 * c.dtMax, c.worstCheck, c.verified);
        O.feasible = true;
        O.alpha = a;
        O.Nbar = Nb;
        O.Nrig = c.Nrig;
        O.dtMax = c.dtMax;
        O.verified = c.verified;
        O.deltaZ = c.deltaZ;
        O.cert = rmfield(c, intersect(fieldnames(c), {'AqzV', 'Aqz', 'A0z'}));
        break
    end
    fprintf('\n');
end
save(fullfile(cfg.resultsDir, 's01b.mat'), 'O');
end

function s = yn(b)
if b
    s = 'feasible';
else
    s = 'NOT feasible';
end
end
