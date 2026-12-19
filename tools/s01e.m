function O = s01e(caseName, breakSets)
%S01E  Review S01 with the piecewise storage (cont_rate_cert_pw): the J
%   range of every inverter split into segments. For every set of
%   breakpoints: deployed gamma and alpha with the Corollary-2 bound
%   N_i <= Nbar_i (dtMax >= 1.1 Tc); if infeasible, the same without the
%   N bound (to see how far N_i comes down).
%   OUTPUT results/<case>/s01e.mat, log results/s01e_log_<case>.txt
if nargin < 2
    breakSets = {[], 1.26, [0.68 2.34], [0.5 1.26 3.2]};
end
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
diary(fullfile(root, 'results', ['s01e_log_' caseName '.txt']));
cl = onCleanup(@() diary('off'));
M   = load_phase(cfg, 0);
S5  = load_phase(cfg, 5);
Jb  = S5.limits.Jbox;
gam = S5.limits.gamma(:)';
aDep = S5.limits.cert.alpha;
Tc  = cfg.screen.Tc;
K   = sum(gam ./ Jb(:, 1)' .^ 2);
Nb  = 4 * aDep / (1.1 * Tc * K) * ones(1, P.nInv);
fprintf('\n=== S01e piecewise storage: %s | gamma %s, alpha %.4f, Nbar %.1f (dtMax >= 1.1 Tc) ===\n', ...
        caseName, mat2str(gam, 3), aDep, Nb(1));
O = struct('caseName', caseName, 'runs', {{}}, 'Nbar', Nb);
fOut = fullfile(cfg.resultsDir, 's01e.mat');
for b = 1:numel(breakSets)
    br = breakSets{b};
    c = cont_rate_cert_pw(cfg, P, M.net, Jb, gam, aDep, struct('breaks', br, 'Nbar', Nb));
    report(sprintf('breaks %-18s with N bound', mat2str(br, 3)), c);
    O.runs{end + 1} = keep(c, br, true);
    save(fOut, 'O');
    if c.solveInfo.ok
        break
    end
    c = cont_rate_cert_pw(cfg, P, M.net, Jb, gam, aDep, struct('breaks', br));
    report(sprintf('breaks %-18s no N bound  ', mat2str(br, 3)), c);
    O.runs{end + 1} = keep(c, br, false);
    save(fOut, 'O');
end
end

function report(name, c)
fprintf('   %s: %s (%s, %.0f s)', name, yn(c.solveInfo.ok), c.solveInfo.text, c.solveInfo.time_s);
if c.solveInfo.ok
    fprintf(' -> exact N %s, dtMax %.1f us, min eig P %.3g, code test %.1e, verified %d', ...
            mat2str(c.Nrig, 4), 1e6 * c.dtMax, c.epsLow, c.worstCheck, c.verified);
end
fprintf('\n');
end

function s = keep(c, br, withN)
s = struct('breaks', br, 'withNbound', withN, 'ok', c.solveInfo.ok, 'text', c.solveInfo.text, ...
           'time_s', c.solveInfo.time_s, 'Nrig', c.Nrig, 'dtMax', c.dtMax, 'verified', c.verified, ...
           'worstCheck', c.worstCheck);
if c.solveInfo.ok
    s.cert = c;
end
end

function s = yn(b)
if b
    s = 'feasible';
else
    s = 'NOT feasible';
end
end
