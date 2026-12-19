function O = s01c(caseName)
%S01C  Review S01 for the 4-inverter case: the S01b solves (margin
%   maximised, N bound) were reported infeasible within seconds, while a
%   pure feasibility problem at a much larger rate (32 s/s, alpha 0) was
%   feasible - a numerical, not a structural, failure is likely. Here every
%   step is a FEASIBILITY problem (delta = deltaMin), and the solver message
%   is printed:
%     1  deployed gamma, alpha 0, no N bound
%     2  deployed gamma, deployed alpha, no N bound
%     3  deployed gamma, alpha = 1, 0.75, 0.5, 0.25 x deployed, N bound for dtMax >= 1.1 Tc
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
diary(fullfile(root, 'results', ['s01c_log_' caseName '.txt']));
cl = onCleanup(@() diary('off'));
M   = load_phase(cfg, 0);
S5  = load_phase(cfg, 5);
Jb  = S5.limits.Jbox;
gam = S5.limits.gamma(:)';
aDep = S5.limits.cert.alpha;
Tc  = cfg.screen.Tc;
K   = sum(gam ./ Jb(:, 1)' .^ 2);
fprintf('\n=== S01c (feasibility form): %s ===\n', caseName);
O = struct('caseName', caseName, 'steps', {{}});
fe = struct('feasOnly', true);
c = cont_rate_cert(cfg, P, {M.net}, Jb, gam, 0, fe);
say('deployed gamma, alpha 0, no N bound', c);
O.steps{end + 1} = pick(c, 0, []);
c = cont_rate_cert(cfg, P, {M.net}, Jb, gam, aDep, fe);
say(sprintf('deployed gamma, alpha %.4f, no N bound', aDep), c);
O.steps{end + 1} = pick(c, aDep, []);
for fa = [1 0.75 0.5 0.25]
    a = fa * aDep;
    Nb = 4 * a / (1.1 * Tc * K) * ones(1, P.nInv);
    fe.Nbar = Nb;
    c = cont_rate_cert(cfg, P, {M.net}, Jb, gam, a, fe);
    say(sprintf('deployed gamma, alpha %.4f, Nbar %.1f', a, Nb(1)), c);
    O.steps{end + 1} = pick(c, a, Nb);
    if c.solveInfo.ok
        break
    end
end
save(fullfile(cfg.resultsDir, 's01c.mat'), 'O');
end

function say(name, c)
fprintf('   %-45s: %s (%s, %.0f s)', name, tf(c.solveInfo.ok), c.solveInfo.text, c.solveInfo.time_s);
if c.solveInfo.ok
    fprintf(' -> rigorous N %s, dtMax %.1f us, code test %.1e, verified %d', mat2str(c.Nrig, 4), ...
            1e6 * c.dtMax, c.worstCheck, c.verified);
end
fprintf('\n');
end

function s = pick(c, a, Nb)
s = struct('alpha', a, 'Nbar', Nb, 'ok', c.solveInfo.ok, 'text', c.solveInfo.text, ...
           'Nrig', c.Nrig, 'dtMax', c.dtMax, 'verified', c.verified);
end

function s = tf(b)
if b
    s = 'feasible';
else
    s = 'NOT feasible';
end
end
