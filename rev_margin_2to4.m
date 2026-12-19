% REV_MARGIN_2TO4  Supervisor review (Dec 2026), comment 2: independent
%   verification of the continuous certificates of the 2-, 3- and 4-inverter
%   systems (the storages of S01f used in the paper), with explicit margins,
%   solver residuals and conditioning; re-solve with a larger margin where
%   the verified margin is too small.
%
%   RUN ON YOUR OWN PC, from the GFM_RateCert folder:   rev_margin_2to4
%   ONE MATLAB SESSION ONLY. Each system is saved as soon as it is done; if
%   MATLAB stops, run the script again and it continues with the next system.
%
%   PER SYSTEM
%   1) load results/<case>/s01f.mat (the storage of the paper)
%   2) tools/rev_verify_cert: fixed-storage margin SDP + independent
%      double-precision check (+ INTLAB if installed)
%   3) if the certified extra margin is not clearly above the numerical
%      error, re-solve the certificate with a larger state margin
%      (deltaMin 1e-4, then 1e-5) and tight MOSEK tolerances, verify it,
%      and recompute Theorem 3 and the admissible module period with it
%      (results/<case>/s01r.mat, s01_perf_s01r.mat)
%
%   OUTPUT  results/<case>/rev_margin.mat, log results/rev_margin_log_<case>.txt
%   TIME    about as long as S01f: minutes (2 inverters) to ~2-3 h (4 inverters)

cases = {'2inv', 'cigreLV', 'cigreLV4'};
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

summary = cell(0, 8);
for k = 1:numel(cases)
    cn = cases{k};
    co  = struct('caseName', cn, 'phases', 0:5, 'dryRun', false, 'forceRerun', false, ...
                 'continueAfterFail', false, 'useSimulink', false);
    cfg = default_settings(co, root);
    cfg.quiet = true;
    outFile = fullfile(cfg.resultsDir, 'rev_margin.mat');
    if exist(outFile, 'file')
        t = load(outFile);
        if isfield(t.RM, 'done') && t.RM.done && ~isnan(t.RM.verifyS01f.margin)
            fprintf('%s: already done (delete %s to redo)\n', cn, outFile);
            summary(end + 1, :) = row_of(t.RM); %#ok<SAGROW>
            continue
        end
    end
    diary(fullfile(root, 'results', ['rev_margin_log_' cn '.txt']));
    fprintf('\n===== %s  %s =====\n', cn, datestr(now));
    try
        P = feval(['params_' cn]);
        M = load_phase(cfg, 0);
        src = load(fullfile(cfg.resultsDir, 's01f.mat'));
        O = src.O;
        c = O.cert;
        fprintf('S01f storage: alpha %.4f, dtMax %.1f us, code test %.2e, solve: %s\n', ...
                c.alpha, 1e6 * c.dtMax, c.worstCheck, c.solveInfo.text);
        if isfield(c.solveInfo, 'minPrimalResidual')
            fprintf('   original solve: min primal residual %.2e, solver time %.0f s\n', ...
                    c.solveInfo.minPrimalResidual, c.solveInfo.time_s);
        end
        if isfield(c, 'deltaZ')
            dl = c.deltaZ;
        else
            dl = cfg.lmi.deltaMin;              % cont_rate_cert_pw uses it as a fixed margin
        end
        RM = struct('caseName', cn, 'done', false, 'source', 's01f', 'alpha', c.alpha, ...
                    'dtMax', c.dtMax, 'gamma', c.gamma);
        fprintf('\n-- verification of the S01f storage --\n');
        cfg.solver.final = true;
        RM.verifyS01f = rev_verify_cert(cfg, P, M.net, c, dl);
        V = RM.verifyS01f;
        ok = V.verified && V.margin > 1e-6;
        RM.resolved = false;
        if ~ok
            fprintf('\n-- margin too small: re-solve with a larger state margin --\n');
            S5 = load_phase(cfg, 5);
            Jb = S5.limits.Jbox;
            gam = S5.limits.gamma(:)';
            Ed = M.eq.Ed(:);
            for dmin = [1e-4, 1e-5]
                cfg.lmi.deltaMin = dmin;
                if P.nInv >= 4
                    c2 = cont_rate_cert_pw(cfg, P, M.net, Jb, gam, O.alpha, ...
                         struct('breaks', [], 'Nbar', O.Nbar, 'perfEd', Ed, 'perfEllOnly', true));
                    dl2 = dmin;
                else
                    w = (P.gridCode.dfMax / P.gridCode.rocofMax)^2;
                    c2 = cont_rate_cert(cfg, P, {M.net}, Jb, gam, O.alpha, struct('Nbar', O.Nbar, ...
                         'perfEd', Ed, 'perfRoc', true, 'perfW', w));
                    dl2 = dmin;
                    if isfield(c2, 'deltaZ')
                        dl2 = c2.deltaZ;
                    end
                end
                fprintf('   deltaMin %.0e: %s (%s, %.0f s)\n', dmin, yn(c2.solveInfo.ok), ...
                        c2.solveInfo.text, c2.solveInfo.time_s);
                if ~c2.solveInfo.ok
                    continue
                end
                fprintf('   dtMax %.1f us, code test %.2e\n', 1e6 * c2.dtMax, c2.worstCheck);
                V2 = rev_verify_cert(cfg, P, M.net, c2, dl2);
                if V2.verified
                    O2 = struct('caseName', cn, 'feasible', true, 'alpha', O.alpha, 'Nbar', O.Nbar, ...
                                'deltaMin', dmin, 'cert', rmfield(c2, intersect(fieldnames(c2), {'AqzV', 'Aqz', 'A0z'})));
                    O = O2; %#ok<NASGU>
                    save(fullfile(cfg.resultsDir, 's01r.mat'), 'O');
                    O = src.O;
                    RM.resolved = true;
                    RM.source = 's01r';
                    RM.deltaMin = dmin;
                    RM.verifyS01r = V2;
                    RM.dtMax = c2.dtMax;
                    break
                end
            end
            if RM.resolved
                diary('off');
                s01_perf(cn, 's01r');               % Theorem 3 and Omega with the new storage
                diary(fullfile(root, 'results', ['rev_margin_log_' cn '.txt']));
            else
                fprintf('   no re-solve was verified: report the S01f margin as numerical evidence only\n');
            end
        end
        RM.done = ~isnan(RM.verifyS01f.margin);    % a run without a working solver is not done
        save(outFile, 'RM');
        summary(end + 1, :) = row_of(RM); %#ok<SAGROW>
    catch err
        fprintf(2, '%s FAILED: %s\n', cn, getReport(err));
    end
    diary('off');
    yalmip('clear');
end

fprintf('\n===== SUMMARY (send results/rev_margin_log_*.txt and results/*/rev_margin.mat) =====\n');
fprintf('%-9s %-6s %12s %12s %10s %10s %9s %s\n', 'case', 'storage', 'margin', '||R||', 'condP', 'condPphys', 'dtMax us', 'verified');
for r = 1:size(summary, 1)
    fprintf('%-9s %-6s %12.3e %12.3e %10.2e %10.2e %9.1f %d\n', summary{r, :});
end
fprintf('*** REV_MARGIN_2TO4 FINISHED %s ***\n', datestr(now));

function r = row_of(RM)
if isfield(RM, 'verifyS01r')
    V = RM.verifyS01r;
else
    V = RM.verifyS01f;
end
r = {RM.caseName, RM.source, V.margin, V.normR, V.condP, V.condPphys, 1e6 * RM.dtMax, V.verified};
end

function s = yn(b)
if b
    s = 'feasible';
else
    s = 'NOT feasible';
end
end
