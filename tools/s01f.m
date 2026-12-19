function O = s01f(caseName)
%S01F  Continuous-domain certificate whose storage is TUNED FOR THEOREM 3
%   (the deployed gridded storage was tuned the same way by perf_storage):
%   same rates, decay alpha and Corollary-2 bound Nbar (dtMax >= 1.1 Tc) as
%   S01b/S01e, plus Ed' P(J) Ed <= 1 and minimise nu_f (h_i P^-1 h_i' <= nu_f),
%   and for 2-3 inverters the RoCoF rows at the corners (weighted as in
%   perf_storage). Then s01_perf evaluates Theorem 3 and Omega rigorously.
%   OUTPUT results/<case>/s01f.mat, log results/s01f_log_<case>.txt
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
diary(fullfile(root, 'results', ['s01f_log_' caseName '.txt']));
cl = onCleanup(@() diary('off'));
M   = load_phase(cfg, 0);
S5  = load_phase(cfg, 5);
Jb  = S5.limits.Jbox;
gam = S5.limits.gamma(:)';
aDep = S5.limits.cert.alpha;
Tc  = cfg.screen.Tc;
K   = sum(gam ./ Jb(:, 1)' .^ 2);
Ed  = M.eq.Ed(:);
fprintf('\n=== S01f continuous certificate tuned for Theorem 3: %s ===\n', caseName);
O = struct('caseName', caseName, 'feasible', false, 'cert', []);
for fa = [1 0.75]
    a = fa * aDep;
    Nb = 4 * a / (1.1 * Tc * K) * ones(1, P.nInv);
    if P.nInv >= 4
        c = cont_rate_cert_pw(cfg, P, M.net, Jb, gam, a, struct('breaks', [], 'Nbar', Nb, 'perfEd', Ed, 'perfEllOnly', true));
    else
        w = (P.gridCode.dfMax / P.gridCode.rocofMax)^2;
        c = cont_rate_cert(cfg, P, {M.net}, Jb, gam, a, struct('Nbar', Nb, 'perfEd', Ed, ...
                           'perfRoc', true, 'perfW', w));
    end
    fprintf('   alpha %.4f, Nbar %.1f: %s (%s, %.0f s)', a, Nb(1), yn(c.solveInfo.ok), c.solveInfo.text, ...
            c.solveInfo.time_s);
    if c.solveInfo.ok
        fprintf(' -> rigorous N %s, dtMax %.1f us, sqrt(nu_f) %.3g, code test %.1e, verified %d\n', ...
                mat2str(c.Nrig, 4), 1e6 * c.dtMax, sqrt(c.nu(1)), c.worstCheck, c.verified);
        O.feasible = true;
        O.alpha = a;
        O.Nbar = Nb;
        O.cert = rmfield(c, intersect(fieldnames(c), {'AqzV', 'Aqz', 'A0z'}));
        break
    end
    fprintf('\n');
end
save(fullfile(cfg.resultsDir, 's01f.mat'), 'O');
diary('off');
if O.feasible
    s01_perf(caseName, 's01f');
end
end

function s = yn(b)
if b
    s = 'feasible';
else
    s = 'NOT feasible';
end
end
