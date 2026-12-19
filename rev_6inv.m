% REV_6INV  Supervisor review (Dec 2026), comment 3: the 6-inverter feeder
%   (cigreLV6) with a module period that satisfies Corollary 1, and a
%   whole-domain (not gridded) certificate.
%
%   RUN ON THE 32 GB PC, from the GFM_RateCert folder:   rev_6inv
%   ONE MATLAB SESSION ONLY. results/cigreLV6 must contain phase0 ... phase5
%   (the files of the 32 GB run of December). Each step is saved when done;
%   run the script again after a stop and it continues with the next step.
%
%   STEP 1  the 8 Phase-5 attacks replayed with the module at Tc = 50 us
%           (full metrics: peak / RMS / RoCoF / settling / current / growth)
%           -> results/cigreLV6/review_Tc50us.mat           (a few hours)
%   STEP 2  whole-domain certificate at the deployed rate and decay rate,
%           with the Corollary-1 bound for Tc = 50 us (cont_rate_cert_pw,
%           no gridding), then the independent check of rev_verify_cert
%           and Theorem 3 with this storage
%           -> results/cigreLV6/rev_cert6.mat, s01_perf_rev_cert6.mat
%           (long: start it in the evening; if MATLAB runs out of memory,
%           send the log and the gridded certificate stays as it is)
%   LOG     results/rev_6inv_log.txt

Tc50 = 50e-6;
cn = 'cigreLV6';
root = pwd;
sub = {'config', 'model', 'pipeline', 'phase1', 'phase2', 'phase3', 'phase4', 'phase5', 'utils', 'tools'};
for s = 1:numel(sub)
    addpath(fullfile(root, sub{s}));
end
if exist('sdpsettings', 'file') ~= 2
    f = dir(fullfile(root, '**', 'sdpsettings.m'));
    if isempty(f)
        error('YALMIP not found on the path.');
    end
    p = strsplit(genpath(fileparts(f(1).folder)), pathsep);
    addpath(strjoin(p(~contains(p, [filesep '.git'])), pathsep));
end
if exist('mosekopt', 'file') ~= 2 && exist('mosekopt', 'file') ~= 3   % MOSEK not on this session's path
    vers = dir('C:\Program Files\Mosek');
    vers = vers([vers.isdir] & ~startsWith({vers.name}, '.'));
    for q = numel(vers):-1:1
        for tb = {'R2019b', 'r2019b', 'r2017a'}
            d = fullfile(vers(q).folder, vers(q).name, 'toolbox', tb{1});
            if isfolder(d) && exist('mosekopt', 'file') ~= 2 && exist('mosekopt', 'file') ~= 3
                addpath(d);
            end
        end
    end
end
if exist('mosekopt', 'file') ~= 2 && exist('mosekopt', 'file') ~= 3
    error('MOSEK not found: add its toolbox folder to the MATLAB path first.');
end
fprintf('MOSEK: %s\n', which('mosekopt'));
resDir = fullfile(root, 'results', cn);
for k = 0:5
    if ~exist(fullfile(resDir, sprintf('phase%d.mat', k)), 'file')
        error('results/%s/phase%d.mat is missing: copy the cigreLV6 results of the 32 GB run first.', cn, k);
    end
end
diary(fullfile(root, 'results', 'rev_6inv_log.txt'));
cl = onCleanup(@() diary('off'));
fprintf('\n===== REV_6INV  %s =====\n', datestr(now));

% ---------------- STEP 1: attacks at Tc = 50 us ----------------
f1 = fullfile(resDir, 'review_Tc50us.mat');
if exist(f1, 'file')
    fprintf('STEP 1 already done (%s)\n', f1);
else
    fprintf('\nSTEP 1: Phase-5 attacks with the module at Tc = %.0f us\n', 1e6 * Tc50);
    old = fullfile(resDir, 'review.mat');
    if exist(old, 'file')
        movefile(old, fullfile(resDir, 'review_before_rev6.mat'));
    end
    setenv('GFM_TC', num2str(Tc50));
    try
        RV = run_review_sims(cn, {'M'});
        setenv('GFM_TC', '');
        movefile(old, f1);
        fprintf('STEP 1 done -> %s\n', f1);
    catch err
        setenv('GFM_TC', '');
        fprintf(2, 'STEP 1 FAILED: %s\n', getReport(err));
    end
    if exist(fullfile(resDir, 'review_before_rev6.mat'), 'file') && ~exist(old, 'file')
        movefile(fullfile(resDir, 'review_before_rev6.mat'), old);
    end
end

% ---------------- STEP 2: whole-domain certificate ----------------
% setenv('GFM_REV6_STEP1ONLY','1') skips it (PC with less memory)
f2 = fullfile(resDir, 'rev_cert6.mat');
if ~isempty(getenv('GFM_REV6_STEP1ONLY'))
    fprintf('STEP 2 skipped (GFM_REV6_STEP1ONLY set)\n');
elseif exist(f2, 'file')
    fprintf('STEP 2 already done (%s)\n', f2);
else
    fprintf('\nSTEP 2: whole-domain certificate (no grid), Tc = %.0f us\n', 1e6 * Tc50);
    co  = struct('caseName', cn, 'phases', 0:5, 'dryRun', false, 'forceRerun', false, ...
                 'continueAfterFail', false, 'useSimulink', false);
    cfg = default_settings(co, root);
    cfg.quiet = true;
    cfg.solver.final = true;
    P  = feval(['params_' cn]);
    M  = load_phase(cfg, 0);
    S5 = load_phase(cfg, 5);
    Jb  = S5.limits.Jbox;
    gam = S5.limits.gamma(:)';
    aDep = S5.limits.cert.alpha;
    K   = sum(gam ./ Jb(:, 1)' .^ 2);
    Ed  = M.eq.Ed(:);
    O = struct('caseName', cn, 'feasible', false, 'Tc', Tc50, 'cert', []);
    for fa = [1, 0.75]
        a  = fa * aDep;
        Nb = 4 * a / (1.1 * Tc50 * K) * ones(1, P.nInv);     % dtMax >= 1.1 Tc
        try
            c = cont_rate_cert_pw(cfg, P, M.net, Jb, gam, a, ...
                struct('breaks', [], 'Nbar', Nb, 'perfEd', Ed, 'perfEllOnly', true));
        catch err
            fprintf(2, '   alpha %.4f: solve FAILED: %s\n', a, err.message);
            continue
        end
        fprintf('   alpha %.4f, Nbar %.1f: %s (%s, %.0f s)\n', a, Nb(1), yn(c.solveInfo.ok), ...
                c.solveInfo.text, c.solveInfo.time_s);
        if c.solveInfo.ok
            fprintf('   dtMax %.1f us (Tc %.0f us -> jitter up to %.1f us), code test %.2e\n', ...
                    1e6 * c.dtMax, 1e6 * Tc50, 1e6 * (c.dtMax - Tc50) / 3, c.worstCheck);
            V = rev_verify_cert(cfg, P, M.net, c, cfg.lmi.deltaMin);
            O.feasible = true;
            O.alpha = a;
            O.Nbar = Nb;
            O.verify = V;
            O.cert = rmfield(c, intersect(fieldnames(c), {'AqzV', 'Aqz', 'A0z'}));
            save(f2, 'O');
            break
        end
    end
    if O.feasible
        diary('off');
        s01_perf(cn, 'rev_cert6');
        diary(fullfile(root, 'results', 'rev_6inv_log.txt'));
    else
        save(fullfile(resDir, 'rev_cert6_failed.mat'), 'O');
        fprintf('STEP 2: no whole-domain certificate found; the gridded one stays.\n');
    end
end
fprintf('*** REV_6INV FINISHED %s: send results/rev_6inv_log.txt and results/cigreLV6/review_Tc50us.mat, rev_cert6.mat ***\n', ...
        datestr(now));

function s = yn(b)
if b
    s = 'feasible';
else
    s = 'NOT feasible';
end
end
