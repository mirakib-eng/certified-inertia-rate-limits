function D = s10_diag(caseName)
%S10_DIAG  Why one common storage fails for the 5 networks of S10, and how
%   large a line/load range ONE storage can cover.
%
%   D = s10_diag('2inv')
%
%   1  nominal + ONE corner at a time (deployed gamma, alpha = 0)
%   2  all 5 networks with frozen J (gamma = 0, alpha = 0): does a common
%      quadratic Lyapunov function exist at all?
%   3  nominal + the 4 corners of a SMALLER range +-r (r = 5, 10, 15, 20 %),
%      deployed gamma; alpha = 0 and the deployed alpha
%
%   OUTPUT results/<case>/s10_diag.mat, log results/s10_diag_<case>.txt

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
cq = cfg;
cq.check.nProp1 = 0;
P   = feval(['params_' caseName]);
diary(fullfile(root, 'results', ['s10_diag_' caseName '.txt']));
cl = onCleanup(@() diary('off'));
M   = load_phase(cfg, 0);
S5  = load_phase(cfg, 5);
Jb  = S5.limits.Jbox;
gam = S5.limits.gamma(:)';
aDep = S5.limits.cert.alpha;
fe  = struct('feasOnly', true);
fprintf('\n=== S10 diagnosis: %s ===\n', caseName);
net0 = M.net;
mk = @(fl, fd) make_net(cq, P, fl, fd);
D.caseName = caseName;
% 1 pairs
corners = [0.7 0.5; 0.7 1.5; 1.3 0.5; 1.3 1.5];
D.pairs = zeros(size(corners, 1), 1);
for k = 1:size(corners, 1)
    c = cont_rate_cert(cfg, P, {net0, mk(corners(k, 1), corners(k, 2))}, Jb, gam, 0, fe);
    D.pairs(k) = c.solveInfo.ok;
    fprintf('   nominal + (lines x%.1f, loads x%.1f), gamma deployed, alpha 0: %s\n', corners(k, 1), ...
            corners(k, 2), yn(c.solveInfo.ok));
end
% 2 frozen, all five
nets5 = {net0};
for k = 1:size(corners, 1)
    nets5{end + 1} = mk(corners(k, 1), corners(k, 2)); %#ok<AGROW>
end
c = cont_rate_cert(cfg, P, nets5, Jb, zeros(1, P.nInv), 0, fe);
D.frozenAll5 = c.solveInfo.ok;
fprintf('   all 5 networks, frozen J (gamma 0), alpha 0: %s\n', yn(c.solveInfo.ok));
% 3 smaller ranges
rs = [0.05 0.10 0.15 0.20];
D.range = rs;
D.rangeOK0 = false(size(rs));
D.rangeOKa = false(size(rs));
for k = 1:numel(rs)
    r = rs(k);
    nets = {net0, mk(1 - r, 1 - r), mk(1 - r, 1 + r), mk(1 + r, 1 - r), mk(1 + r, 1 + r)};
    c0 = cont_rate_cert(cfg, P, nets, Jb, gam, 0, fe);
    D.rangeOK0(k) = c0.solveInfo.ok;
    if c0.solveInfo.ok
        ca = cont_rate_cert(cfg, P, nets, Jb, gam, aDep);
        D.rangeOKa(k) = ca.solveInfo.ok;
        if ca.solveInfo.ok
            D.rangeCert{k} = rmfield(ca, intersect(fieldnames(ca), {'AqzV', 'Aqz', 'A0z'}));
        end
    end
    fprintf('   lines and loads +-%2.0f %% (5 networks), gamma deployed: alpha 0 %s, alpha %.4f %s\n', ...
            100 * r, yn(D.rangeOK0(k)), aDep, yn(D.rangeOKa(k)));
end
save(fullfile(cfg.resultsDir, 's10_diag.mat'), 'D');
end

function net = make_net(cq, P, fl, fd)
Pv = P;
for l = 1:numel(Pv.lines)
    Pv.lines(l).R = Pv.lines(l).R * fl;
    Pv.lines(l).L = Pv.lines(l).L * fl;
end
for l = 1:numel(Pv.loads)
    Pv.loads(l).P = Pv.loads(l).P * fd;
    Pv.loads(l).Q = Pv.loads(l).Q * fd;
end
eqv = equilibrium(cq, Pv);
net = build_network(cq, Pv, eqv);
end

function s = yn(b)
if b
    s = 'feasible';
else
    s = 'NOT feasible';
end
end
